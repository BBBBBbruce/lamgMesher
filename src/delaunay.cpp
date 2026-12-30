#include "field.hpp"
#include "index.hpp"
#include "insphere.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <numeric>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace lamg::detail {
namespace {
void require(bool ok, const char* message) {
    if(!ok)throw std::invalid_argument(message);
}
#include "stars.hpp"
#include "validate.hpp"

using Link = std::array<int,4>;
using Flags = std::array<signed char,4>;
constexpr int boundary=-1, deleted=-2;

int slot(const Tet& t,int v) {
    for(int j=0;j<4;++j)if(t.v[j]==v)return j;
    throw std::logic_error("inconsistent local face");
}
sphere::Sign test(const Vertex* x,const Tet& t,int v) {
    return sphere::classify(x[t.v[0]].p,x[t.v[1]].p,x[t.v[2]].p,x[t.v[3]].p,x[v].p);
}

// Index each face at its smallest vertex. The other two vertex IDs
// distinguish all the triangles in that link. No writes are shared.
struct Links {
    std::vector<Link> twin;
    std::vector<Flags> side;
    int get(int s) const {return twin[s/4][s%4];}
    int flag(int s) const {return side[s/4][s%4];}
    void put(int s,int other,int mark) {
        twin[s/4][s%4]=other;
        side[s/4][s%4]=static_cast<signed char>(mark);
    }
    void join(int s,int t,int mark) {
        put(s,t,mark);
        if(t>=0)put(t,s,mark);
    }
    void make(const Mesh& m,const Stars& star,int nt) {
        const int nv=int(m.vertices.size());
        twin.assign(m.cells.size(),Link{-1,-1,-1,-1});
        side.assign(m.cells.size(),Flags{});
        int invalid=0;
        std::exception_ptr failure;
#pragma omp parallel num_threads(nt) if(nt>1) reduction(+:invalid)
        {
            std::vector<std::pair<Key,int>> v;
#pragma omp for schedule(dynamic,128)
            for(int i=0;i<nv;++i) {
              try {
                v.clear();
                for(int k=star.begin[i];k<star.begin[i+1];++k){
                    int id=star.entries[k],j=id%4;
                    const auto& t=m.cells[id/4];
                    for(int a=1;a<=3;++a) {
                        int p=t.v[(j+1+a%3)%4],q=t.v[(j+1+(a+1)%3)%4];
                        if(i<p && i<q)v.emplace_back(edge(p,q),4*(id/4)+(j+a)%4);
                    }
                }
                std::sort(v.begin(),v.end());
                for(size_t a=0;a+1<v.size();++a)if(v[a].first==v[a+1].first) {
                    if(a+2<v.size() && v[a].first==v[a+2].first)++invalid;
                    join(v[a].second,v[a+1].second,0);
                    ++a;
                }
              } catch(...) {
#pragma omp critical(lamg_link_error)
                {if(!failure)failure=std::current_exception();}
              }
            }
        }
        if(failure)std::rethrow_exception(failure);
        require(invalid==0,"non-manifold volume face");
    }
    DelaunayAudit scan(const Mesh& m,int nt,std::vector<int>* queue) {
        int count=0,bad=0,ties=0,exact=0;
        std::exception_ptr failure;
#pragma omp parallel for schedule(static) num_threads(nt) if(nt>1) reduction(+:count,bad,ties,exact)
        for(int i=0;i<int(m.cells.size());++i) {
          try {
            for(int a=0;a<4;++a) {
                int t=twin[i][a];
                if(t<=4*i+a)continue;
                int v=m.cells[t/4].v[t%4];
                auto hit=test(m.vertices.data(),m.cells[i],v);
                side[i][a]=side[t/4][t%4]=static_cast<signed char>(hit.side);
                ++count;
                bad+=hit.side>0;
                ties+=hit.side==0;
                exact+=hit.slow;
            }
          } catch(...) {
#pragma omp critical(lamg_sphere_error)
            {if(!failure)failure=std::current_exception();}
          }
        }
        if(failure)std::rethrow_exception(failure);
        if(queue) {
            queue->reserve(bad);
            for(int i=0;i<int(twin.size());++i)for(int a=0;a<4;++a)
                if(side[i][a]>0 && twin[i][a]>4*i+a)queue->push_back(4*i+a);
        }
        return {count,bad,ties,exact};
    }
};

struct Shape {
    double quality2=1, ratio3=1, angle2=1, volume=0;
    void add(const Vertex* x,Tet t) {
        Point p[4];
        double max2=0,sum=0;
        for(int i=0;i<4;++i) {
            p[i]=x[t.v[i]].p;
            for(int j=0;j<i;++j){
                double k=len2(p[i],p[j]);
                sum+=k;max2=std::max(max2,k);
            }
        }
        const double v=det(p),v2=v*v;
        if(!(v>0)) { quality2=0;return; }
        volume+=v;
        quality2=std::min(quality2,v2/(max2*max2*max2));
        ratio3=std::min(ratio3,432*v2/(sum*sum*sum));
        // Squared sine of the smallest internal dihedral angle.
        // Only acute interior angles can attain the minimum.
        Point n[4];
        for(int i=0;i<4;++i){
            int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;
            n[i]=cross(sub(p[k],p[j]),sub(p[l],p[j]));
            if(i%2)n[i]=mul(n[i],-1);
            for(int f=0;f<i;++f){
                double y=dot(n[i],n[f]);
                if(y<0)angle2=std::min(angle2,1-y*y/(dot(n[i],n[i])*dot(n[f],n[f])));
            }
        }
    }
};

struct Piece {
    Tet t{};
    int id=-1,missing=-1;
};
struct Exterior {
    int item,pos,other,mark;
};

// A face has two tips p and q, and a cyclically ordered ring a,b,c.
// Opposite cells are indexed by the one vertex of the five that they omit.
// This lets the replacement reuse the six exterior faces exactly.
struct Legalize {
    Mesh& m;
    Links& adj;
    const Lookup& field;
    DelaunayReport& report;
    Options options;
    int nb;
    std::vector<int> free_cells;
    int hint=-1;
    int live;
    int bad;
    Legalize(Mesh& mesh,Links& links,const Lookup& lookup,DelaunayReport& r,Options opt,int n)
        :m(mesh),adj(links),field(lookup),report(r),options(opt),nb(n),
         live(int(mesh.cells.size())),bad(r.before.violations) {}

    bool attempt(int face,std::vector<int>& next) {
        if(face<0 || adj.flag(face)<=0)return false;
        int other=adj.get(face);
        if(other<0)return false;
        const Vertex* x=m.vertices.data();
        const int i=face/4,j=other/4,k=face%4;
        const Tet a=m.cells[i],b=m.cells[j];
        int p=a.v[k],q=b.v[other%4];
        int ring[3]={a.v[(k+1)%4],a.v[(k+2)%4],a.v[(k+3)%4]};
        if(k%2)std::swap(ring[1],ring[2]);
        Piece old[3]={{a,i,q},{b,j,p},{}},fresh[3];
        int no=2,nf=0;
        for(int z=0;z<3;++z) {
            int omit=ring[(z+2)%3];
            Tet t{p,q,ring[z],ring[(z+1)%3]};
            Point y[4]={x[p].p,x[q].p,x[t.v[2]].p,x[t.v[3]].p};
            if(det(y)>0) {
                fresh[nf++]={t,-1,omit};
            }else{
                int l=adj.twin[i][slot(a,omit)],r=adj.twin[j][slot(b,omit)];
                if(no!=2 || l<0 || r<0 || l/4!=r/4 || l==r ||
                   m.cells[l/4].v[l%4]!=q || m.cells[r/4].v[r%4]!=p) {
                    ++report.geometry_rejects;return false;
                }
                old[no++]={m.cells[l/4],l/4,omit};
            }
        }
        if(nf==3) {
            if(live>=options.max_cells){++report.cap_rejects;return false;}
            // Only a 2->3 flip adds an edge. Check its actual midpoint
            // against the original linear field, including seed crossings.
            auto mid=midpoint(x[p],x[q]);
            double h=field.sample(mid.p,hint);
            double d2=len2(x[p].p,x[q].p);
            if(!(h>0 && d2>=options.min_spacing*options.min_spacing*h*h &&
                 d2<=options.max_ratio*options.max_ratio*h*h)){
                ++report.size_rejects;return false;
            }
        }
        Shape cur,trial;
        for(int u=0;u<nf;++u){
            auto t=fresh[u].t;
            if(t.v[0]<nb&&t.v[1]<nb&&t.v[2]<nb&&t.v[3]<nb){
                ++report.shape_rejects;return false;
            }
            trial.add(x,t);
        }
        for(int u=0;u<no;++u)cur.add(x,old[u].t);
        // Preserve the input quality floor. Limit new slivers using the
        // local mean ratio and smallest angle (0.30 and 10 degrees).
        double floor=std::max(m.stats.min_quality,0.035);
        if(!(trial.quality2>1.e-20 && trial.quality2>=std::min(cur.quality2,floor*floor)
            && trial.ratio3>=std::min(cur.ratio3,.30*.30*.30)
            && trial.angle2>=std::min(cur.angle2,.0301536896070458)
            && std::abs(trial.volume-cur.volume)<cur.volume*1.e-11)) {
            ++report.shape_rejects;return false;
        }
        if(test(x,fresh[0].t,fresh[0].missing).side>=0){
            ++report.geometry_rejects;return false;
        }
        // Count changes on the full affected set, including every face
        // abutting the rest of the mesh. The new internal faces are legal.
        int previous=0,after=0,ne=0;
        Exterior exterior[6];
        for(int u=0;u<no;++u) {
            for(int v=u+1;v<no;++v)
                previous+=adj.side[old[u].id][slot(old[u].t,old[v].missing)]>0;
            for(int v=0;v<nf;++v) {
                int ori=4*old[u].id+slot(old[u].t,fresh[v].missing);
                int across=adj.get(ori),mark=0;
                int side=slot(fresh[v].t,old[u].missing);
                if(across>=0){
                    previous+=adj.flag(ori)>0;
                    int outside=m.cells[across/4].v[across%4];
                    mark=test(x,fresh[v].t,outside).side;
                    after+=mark>0;
                }
                exterior[ne++]={v,side,across,mark};
            }
        }
        require(ne==6,"invalid flip cavity");
        // A strict improvement pays for the cost of altering the cavity.
        if(after>=previous){
            ++report.conflict_rejects;return false;
        }
        for(int u=0;u<2;++u)fresh[u].id=old[u].id;
        if(no==3) {
            ++report.flips32;
            free_cells.push_back(old[2].id);
            m.cells[old[2].id].v[0]=-1;
            adj.twin[old[2].id].fill(deleted);
            adj.side[old[2].id].fill(0);
            --live;
        }else{
            ++report.flips23;
            if(free_cells.empty()) {
                fresh[2].id=int(m.cells.size());
                m.cells.emplace_back();
                adj.twin.emplace_back();
                adj.side.emplace_back();
            }else{
                fresh[2].id=free_cells.back();
                free_cells.pop_back();
            }
            ++live;
        }
        for(int u=0;u<nf;++u) {
            auto& cell=fresh[u];
            m.cells[cell.id]=cell.t;
            for(int v=0;v<u;++v) {
                int l=4*cell.id+slot(cell.t,fresh[v].missing);
                int r=4*fresh[v].id+slot(fresh[v].t,cell.missing);
                adj.join(l,r,-1);
            }
        }
        for(const auto& arc:exterior) {
            int w=4*fresh[arc.item].id+arc.pos;
            adj.join(w,arc.other,arc.mark);
            if(arc.mark>0)next.push_back(w);
            if(arc.other<0)continue;
            // A neighbouring cavity can become flippable after this edit.
            int base=arc.other/4;
            for(int a0=0;a0<4;++a0)
                if(adj.side[base][a0]>0)next.push_back(4*base+a0);
        }
        bad+=after-previous;
        return true;
    }
    void run(std::vector<int>& current) {
        std::vector<int> next;
        for(int pass=0;pass<16&&!current.empty();++pass) {
            ++report.passes;
            next.clear();
            for(int s:current)attempt(s,next);
            std::sort(next.begin(),next.end());
            next.erase(std::unique(next.begin(),next.end()),next.end());
            current.swap(next);
        }
        if(live<int(m.cells.size()))
            m.cells.erase(std::remove_if(m.cells.begin(),m.cells.end(),[](Tet t){return t.v[0]<0;}),m.cells.end());
    }
};
} // namespace
} // namespace lamg::detail

namespace lamg {
Mesh Plan::adapt_delaunay(const std::vector<double>& h,Options opt,DelaunayReport& report) const {
    using namespace detail;
    report={};
    Mesh m=adapt(h,opt);
    Stars stars;
    stars.reset(m,opt.threads);
    Links links;
    links.make(m,stars,opt.threads);
    std::vector<int> queue;
    report.after=report.before=links.scan(m,opt.threads,&queue);
    require(2LL*report.before.interior+int(shell_.size())==4LL*int(m.cells.size()),"incorrect interior face count");
    if(queue.empty() || !opt.sweeps || m.stats.stop==Stop::round_limit || m.stats.stop==Stop::cell_limit)return m;
    std::vector<Coeff> coeff;
    Lookup field=geometry_->view(h,coeff);
    Legalize solver(m,links,field,report,opt,nb_);
    solver.run(queue);
    if(report.flips23+report.flips32==0)return m;
    stars.reset(m,opt.threads);
    std::vector<int> hints(m.vertices.size(),0);
    validate(m,stars,field,hints,nb_,fixed_,shell_,volume6_,opt);
    m.stats.stop=m.stats.long_interior?Stop::quality:Stop::satisfied;
    links.make(m,stars,opt.threads);
    report.after=links.scan(m,opt.threads,nullptr);
    require(report.after.violations==solver.bad && solver.bad<=report.before.violations &&
            2LL*report.after.interior+int(shell_.size())==4LL*int(m.cells.size()),"inconsistent Delaunay audit");
    return m;
}
} // namespace lamg
