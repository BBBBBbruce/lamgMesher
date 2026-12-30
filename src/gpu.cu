#include <cuda_runtime.h>
#include "place.hpp"
#include <algorithm>
#include <string>

namespace lamg::detail {
namespace {
constexpr int block = 256;
int grid(int n) { return (n+block-1)/block; }
void check(cudaError_t e) {
    if (e != cudaSuccess) throw std::runtime_error(std::string("CUDA - ")+cudaGetErrorString(e));
}

template<class T> struct Buffer {
    T* p = nullptr;
    int cap = 0;
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() { if (p) cudaFree(p); }
    void reserve(int n, int keep = 0) {
        if (cap >= n) return;
        // Grow geometrically without preallocating the user's entire cell budget.
        int next = std::max(n,cap>100000000?cap+cap/2:cap*2);
        Buffer tmp;
        check(cudaMalloc(&tmp.p,sizeof(T)*next));
        if (keep) check(cudaMemcpy(tmp.p,p,sizeof(T)*keep,cudaMemcpyDeviceToDevice));
        std::swap(p,tmp.p);
        cap = next;
    }
    void from(const T* src, int n) {
        reserve(n);
        check(cudaMemcpy(p,src,sizeof(T)*n,cudaMemcpyHostToDevice));
    }
    void to(T* dst, int n) {
        check(cudaMemcpy(dst,p,sizeof(T)*n,cudaMemcpyDeviceToHost));
    }
};

struct Summary { Counts batch; int added; };
struct Slot { Key key; int veto, owner; };
struct AtomicTable {
    Slot* slots; int capacity;
    __device__ int insert(Key k,int veto,bool& first)const{
        unsigned s=__umulhi(hash(k),unsigned(capacity));
        for(;;){
            Key prev=atomicCAS(&slots[s].key,0ULL,k);
            if(!prev || prev==k){
                first=!prev;
                if(veto)atomicOr(&slots[s].veto,veto);
                return int(s);
            }
            if(++s==unsigned(capacity))s=0;
        }
    }
    __device__ Key key(int s)const{return slots[s].key;}
    __device__ int flags(int s)const{return slots[s].veto;}
    __device__ int owner(int s)const{return slots[s].owner;}
    __device__ void vote(int s,int v)const{atomicMin(&slots[s].owner,v);}
};
__global__ void initialize(Active* current,int n){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n)current[i]={i,dirty|all_edges};
}
__global__ void clear(AtomicTable t,int n,Summary* total){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i==0)*total=Summary{};
    if(i<t.capacity)t.slots[i]={0,0,n};
}
__global__ void mark(Active* current,int n,const Tet* c,const Vertex* x,const Key* fixed,int nf,int nb,
                     Options opt,AtomicTable table,Choices* lists,int new_since,Summary* total){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    int v=i<n?propose(current[i],c,x,fixed,nf,nb,opt,table,lists[i],new_since):0;
    for(int off=16;off;off>>=1)v+=__shfl_down_sync(0xffffffffu,v,off);
    if(!(threadIdx.x%32) && v)atomicAdd(&total->added,v);
}
__global__ void vote(Active* current,int n,const Choices* lists,const Vertex* x,AtomicTable table,int* best){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n)best[i]=choose(current[i],i,lists[i],table,x);
}
__device__ Counts prefix32(Counts a) {
    for(int off=1;off<32;off*=2) {
        Counts b{__shfl_up_sync(0xffffffffu,a.nodes,off),__shfl_up_sync(0xffffffffu,a.cells,off),
                 __shfl_up_sync(0xffffffffu,a.active,off)};
        if((threadIdx.x&31)>=off)a=add(a,b);
    }
    return a;
}
__device__ Counts prefix(Counts a,Counts* sums) {
    unsigned lane=threadIdx.x%32,warp=threadIdx.x/32;
    Counts s=prefix32(a);
    if(lane==31)sums[warp]=s;
    __syncthreads();
    if(warp==0){
        Counts b=prefix32(lane<block/32?sums[lane]:Counts{});
        if(lane<block/32)sums[lane]=b;
    }
    __syncthreads();
    if(warp)s=add(s,sums[warp-1]);
    return {s.nodes-a.nodes,s.cells-a.cells,s.active-a.active};
}
__global__ void rank_local(const Active* current,int n,const int* best,AtomicTable table,Counts* offsets,Counts* totals){
    __shared__ Counts sums[block/32];
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    Counts local=i<n?count(i,current[i],best[i],table):Counts{};
    auto v=prefix(local,sums);
    if(i<n)offsets[i]=v;
    if(threadIdx.x==block-1)totals[blockIdx.x]=add(v,local);
}
__global__ void rank_blocks(Counts* totals,int n,Summary* result){
    __shared__ Counts sums[block/32];
    Counts carry{};
    for(int start=0;start<n;start+=block){
        int i=start+threadIdx.x;
        Counts a=i<n?totals[i]:Counts{};
        Counts off=prefix(a,sums);
        if(i<n)totals[i]=add(off,carry);
        carry=add(carry,sums[block/32-1]);
        __syncthreads();
    }
    if(!threadIdx.x)result->batch=carry;
}
struct Ranks {
    const Counts *offset,*sum;
    __device__ Counts operator[](int i)const{return add(offset[i],sum[i/block]);}
};
__global__ void emit(const Active* current,Counts old,const int* best,AtomicTable t,Vertex* x,
                     Tet* c,Ranks ranks,Active* next,int kept,int nb){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<old.active)commit(i,current[i],best[i],t,x,c,old,ranks,next,kept,nb);
}
}
void cuda_refine(Mesh& m,const std::vector<Key>& fixed,int nb,Options opt) {
    Buffer<Vertex> x;
    Buffer<Tet> c;
    Buffer<Active> current,next;
    Buffer<Key> boundary;
    // Round-local data have a common lifetime. One allocation covers
    // all five arrays. No device memory survives the API call.
    Buffer<Key> scratch;
    Buffer<Summary> summary;
    Counts old{int(m.vertices.size()),int(m.cells.size()),int(m.cells.size())};
    x.from(m.vertices.data(),old.nodes);
    c.from(m.cells.data(),old.cells);
    boundary.from(fixed.data(),int(fixed.size()));
    summary.reserve(1);current.reserve(old.active);
    initialize<<<grid(old.active),block>>>(current.p,old.active);
    check(cudaGetLastError());
    int since=0,pending=0;
    for(;;) {
        int n=old.active;
        m.stats.scanned+=n;
        m.stats.dense+=old.cells;
        int capacity=3*n;
        size_t bytes=sizeof(Slot)*capacity+(sizeof(Choices)+sizeof(int)+sizeof(Counts))*n+sizeof(Counts)*grid(n);
        scratch.reserve(int((bytes+sizeof(Key)-1)/sizeof(Key)));
        Slot* slots=reinterpret_cast<Slot*>(scratch.p);
        Choices* lists=reinterpret_cast<Choices*>(slots+capacity);
        int* best=reinterpret_cast<int*>(lists+n);
        Counts* offset=reinterpret_cast<Counts*>(best+n);
        Counts* totals=offset+n;
        AtomicTable table{slots,capacity};
        clear<<<grid(capacity),block>>>(table,n,summary.p);
        check(cudaGetLastError());
        mark<<<grid(n),block>>>(current.p,n,c.p,x.p,boundary.p,int(fixed.size()),nb,opt,table,lists,since,summary.p);
        check(cudaGetLastError());
        vote<<<grid(n),block>>>(current.p,n,lists,x.p,table,best);
        check(cudaGetLastError());
        rank_local<<<grid(n),block>>>(current.p,n,best,table,offset,totals);
        check(cudaGetLastError());
        rank_blocks<<<1,block>>>(totals,grid(n),summary.p);
        check(cudaGetLastError());
        Summary host;
        summary.to(&host,1);
        pending+=host.added;
        if(finish(m.stats,opt,old.cells,host.batch,pending))break;
        int kept=host.batch.active;
        next.reserve(kept+host.batch.cells);
        x.reserve(old.nodes+host.batch.nodes,old.nodes);
        c.reserve(old.cells+host.batch.cells,old.cells);
        emit<<<grid(n),block>>>(current.p,old,best,table,x.p,c.p,{offset,totals},next.p,kept,nb);
        check(cudaGetLastError());
        pending-=host.batch.nodes;
        since=old.nodes;
        old={old.nodes+host.batch.nodes,old.cells+host.batch.cells,kept+host.batch.cells};
        std::swap(current.p,next.p);std::swap(current.cap,next.cap);
    }
    m.vertices.resize(old.nodes);m.cells.resize(old.cells);
    x.to(m.vertices.data(),old.nodes);c.to(m.cells.data(),old.cells);
}

namespace {
// Different kernels keep the trial-heavy tail pass out of the register
// budget of the four regular sweeps. A complete warp owns one vertex.
template<int phase>
__global__ void move_group(MoveMesh mesh,MoveStars stars,Lookup field,int* hints,
                           const int* order,int n,Options opt,int* accepted){
    int k=int(blockIdx.x*blockDim.x+threadIdx.x)/32;
    if(k>=n)return;
    int i=order[k];
    int hint=hints[i];
    bool moved;
    if constexpr(phase==2)moved=polish(mesh,stars,i,field,hint,opt.quality,.27*.27);
    else moved=relax<phase==0>(mesh,stars,i,field,larger(.035,opt.quality),hint);
    if(!lane()){
        if(moved)atomicAdd(accepted,1);
        hints[i]=hint;
    }
}
}
int cuda_place(Mesh& m,const int* begin,const int* entries,const Grid& geometry,
               const std::vector<Coeff>& values,std::vector<int>& hints,
               const std::vector<std::vector<int>>& groups,Options opt){
    if(groups.empty())return 0;
    int nv=int(m.vertices.size()),nc=int(m.cells.size());
    std::vector<int> order;
    order.reserve(nv);
    for(const auto& batch:groups)order.insert(order.end(),batch.begin(),batch.end());

    Buffer<Vertex> x;
    Buffer<Tet> cells;
    Buffer<int> starts,links,ids,cache,accepted,indices;
    Buffer<unsigned> offsets;
    Buffer<Basis> basis;
    Buffer<Coeff> coeff;
    x.from(m.vertices.data(),nv);
    cells.from(m.cells.data(),nc);
    starts.from(begin,nv+1);
    links.from(entries,4*nc);
    ids.from(order.data(),int(order.size()));
    cache.from(hints.data(),nv);
    basis.from(geometry.map.data(),int(geometry.map.size()));
    coeff.from(values.data(),int(values.size()));
    if(geometry.cells.size()>size_t(2147483647))throw std::runtime_error("device grid too large");
    indices.from(geometry.cells.data(),int(geometry.cells.size()));
    offsets.from(geometry.offsets.data(),int(geometry.offsets.size()));
    int total=0;
    accepted.from(&total,1);
    Lookup field{geometry.lattice,basis.p,coeff.p,indices.p,offsets.p};
    for(int sweep=0;sweep<opt.sweeps+int(opt.polish);++sweep){
        int start=0;
        for(const auto& batch:groups){
            int n=int(batch.size());
            int blocks=(n+3)/4;
            MoveMesh mesh{x.p,cells.p};
            MoveStars stars{starts.p,links.p};
            if(sweep==opt.sweeps)
                move_group<2><<<blocks,128>>>(mesh,stars,field,cache.p,ids.p+start,n,opt,accepted.p);
            else if(sweep)
                move_group<1><<<blocks,128>>>(mesh,stars,field,cache.p,ids.p+start,n,opt,accepted.p);
            else
                move_group<0><<<blocks,128>>>(mesh,stars,field,cache.p,ids.p+start,n,opt,accepted.p);
            check(cudaGetLastError());
            start+=n;
        }
    }
    accepted.to(&total,1);
    x.to(m.vertices.data(),nv);
    cache.to(hints.data(),nv);
    return total;
}
}
