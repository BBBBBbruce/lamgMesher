#include "refine.hpp"
#include <atomic>
#include <algorithm>
#include <memory>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace lamg::detail {
namespace {
constexpr auto relaxed=std::memory_order_relaxed;
struct Claim {
    std::atomic<Key> key;
    std::atomic<int> veto,owner;
};
struct CpuTable {
    Claim* slot;
    int capacity;
    int insert(Key k,int veto,bool& first) const {
        unsigned s=unsigned((Key(hash(k))*unsigned(capacity))>>32);
        for(;;){
            auto& claim=slot[s];
            Key prev=claim.key.load(relaxed);
            if(!prev && claim.key.compare_exchange_strong(prev,k,relaxed)) {
                first=true;
                prev=k;
            }
            if(prev==k) {
                if(veto && !(claim.veto.load(relaxed)&veto))claim.veto.fetch_or(veto,relaxed);
                return int(s);
            }
            if(++s==unsigned(capacity))s=0;
        }
    }
    Key key(int s)const{return slot[s].key.load(relaxed);}
    int flags(int s)const{return slot[s].veto.load(relaxed);}
    int owner(int s)const{return slot[s].owner.load(relaxed);}
    void vote(int s,int val)const{
        auto& a=slot[s].owner;
        int prev=a.load(relaxed);
        while(val<prev&&!a.compare_exchange_weak(prev,val,relaxed)){}
    }
};
struct alignas(64) Chunk { Counts size; int added; };
struct Work {
    int capacity=0;
    std::unique_ptr<Active[]> work;
    void reserve(int required){
        if(required<=capacity)return;
        capacity=std::max(required,capacity+capacity/2);
        work.reset(new Active[capacity]);
    }
};
}
void cpu_refine(Mesh& m,const std::vector<Key>& fixed,int nb,Options opt) {
#ifndef _OPENMP
    if(opt.threads!=1)throw std::invalid_argument("multithreading needs OpenMP");
#endif
    std::unique_ptr<Claim[]> claims;
    std::unique_ptr<Choices[]> lists;
    std::unique_ptr<int[]> best;
    std::unique_ptr<Counts[]> offsets;
    std::vector<Chunk> work(opt.threads);
    int capacity=0,n=int(m.cells.size()),pending=0,since=0;
    // Reserve address space once for ordinary growth. Do not touch
    // unused capacity or allocate proportional to a very large user cap.
    int room=std::min(opt.max_cells-n,std::min(800000,64*std::min(n,12500)));
    if(room>0){
        try {
            m.cells.reserve(n+room);
            m.vertices.reserve(m.vertices.size()+room/4);
        } catch(const std::bad_alloc&) { /* geometric growth is sufficient */ }
    }
    Work current,next;
    current.reserve(n);
    for(int i=0;i<n;++i)current.work[i]={i,dirty|all_edges};
    for(;;){
        Counts old{int(m.vertices.size()),int(m.cells.size()),n};
        m.stats.scanned+=n;
        m.stats.dense+=old.cells;
        if(n>capacity){
            capacity=std::max(n,capacity+capacity/2);
            claims.reset(new Claim[2*capacity+capacity/4+1]);
            lists.reset(new Choices[capacity]);
            best.reset(new int[capacity]);
            offsets.reset(new Counts[capacity]);
        }
        // Avoid waking an entire team just to drain the final few votes.
        [[maybe_unused]] int workers=(since>0 && n<768)?1:opt.threads;
        bool proceed=false;
        std::exception_ptr failure;
        Counts batch{};
        // Every live interior edge is represented at every incident cell.
        // A closed conforming mesh has at least three such cells per edge.
        // Six local edges and at least three incident tets imply at most
        // 2n distinct non-surface keys. Keep spare slots even at that bound.
        CpuTable table{claims.get(),2*n+n/4+1};
#pragma omp parallel num_threads(workers) if(workers>1)
        {
#ifdef _OPENMP
            int tid=omp_get_thread_num(),team=omp_get_num_threads();
#else
            int tid=0,team=1;
#endif
            int start=int(1LL*n*tid/team),end=int(1LL*n*(tid+1)/team);
            int added=0;
            int first_slot=int(1LL*table.capacity*tid/team);
            int end_slot=int(1LL*table.capacity*(tid+1)/team);
            for(int i=first_slot;i<end_slot;++i){
                claims[i].key.store(0,relaxed);
                claims[i].owner.store(n,relaxed);
                claims[i].veto.store(0,relaxed);
            }
#pragma omp barrier
            for(int i=start;i<end;++i)
                added+=propose(current.work[i],m.cells.data(),m.vertices.data(),fixed.data(),int(fixed.size()),
                                nb,opt,table,lists[i],since);
#pragma omp barrier
            for(int i=start;i<end;++i)
                best[i]=choose(current.work[i],i,lists[i],table,m.vertices.data());
#pragma omp barrier
            Counts sum{};
            for(int i=start;i<end;++i){
                offsets[i]=sum;
                sum=add(sum,count(i,current.work[i],best[i],table));
            }
            work[tid]={sum,added};
#pragma omp barrier
#pragma omp single
            {
                m.stats.refine_threads=std::max(team,m.stats.refine_threads);
                for(int k=0;k<team;++k){
                    auto chunk=work[k];
                    work[k].size=batch;
                    batch=add(batch,chunk.size);
                    pending+=chunk.added;
                }
                proceed=!finish(m.stats,opt,old.cells,batch,pending);
                if(proceed){
                    try{
                        m.vertices.resize(old.nodes+batch.nodes);
                        m.cells.resize(old.cells+batch.cells);
                        next.reserve(batch.active+batch.cells);
                    }catch(...){failure=std::current_exception();proceed=false;}
                }
            }
            if(proceed){
                for(int i=start;i<end;++i)offsets[i]=add(offsets[i],work[tid].size);
#pragma omp barrier
                for(int i=start;i<end;++i)
                    commit(i,current.work[i],best[i],table,m.vertices.data(),m.cells.data(),old,offsets.get(),
                           next.work.get(),batch.active,nb);
            }
        }
        if(failure)std::rethrow_exception(failure);
        if(!proceed)break;
        n=batch.active+batch.cells;
        pending-=batch.nodes;
        since=old.nodes;
        std::swap(current,next);
    }
}
}
