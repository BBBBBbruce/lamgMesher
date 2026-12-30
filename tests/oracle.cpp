// A slow reference for the work list. Rebuild every edge incidence on
// every pass, test each actual child and compare all arrays in storage order.
#include "lamg.hpp"
#include "src/refine.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <future>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <string>

using namespace lamg;
using namespace lamg::detail;
namespace {
using Face=std::array<int,3>;
using std::vector;
void check(bool pass,const char* s){if(!pass)throw std::runtime_error(s);}
struct Case {
    Domain d;
    vector<double> h;
    std::set<Key> fixed;
};

// The six monotone paths through a voxel produce a conforming subdivision.
Case lattice(int n,unsigned seed){
    std::mt19937 rng(seed);
    auto noise=[&](){return double(rng())/double(rng.max())-.5;};
    Case a;
    auto& d=a.d;
    auto at=[&](int i,int j,int k){return (k*(n+1)+j)*(n+1)+i;};
    vector<int> id((n+1)*(n+1)*(n+1));
    for(bool boundary:{true,false}){
        for(int k=0;k<=n;++k)for(int j=0;j<=n;++j)for(int i=0;i<=n;++i){
            if((i==0||j==0||k==0||i==n||j==n||k==n)!=boundary)continue;
            Point p{double(i),double(j),double(k)};
            if(!boundary){p.x+=.18*noise();p.y+=.18*noise();p.z+=.18*noise();}
            if(boundary)d.boundary.push_back(p);
            id[at(i,j,k)]=int(d.seed.size());
            d.seed.push_back(p);
            a.h.push_back(.46+.42*noise());
        }
    }
    int stride[3]={1,n+1,(n+1)*(n+1)};
    std::map<Face,Tri> outside;
    for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i){
        int x=at(i,j,k);
        std::array<int,3> walk={0,1,2};
        do{
            int y=x+stride[walk[0]],z=y+stride[walk[1]];
            Tet t{id[x],id[y],id[z],id[z+stride[walk[2]]]};
            Point p[4];
            for(int r=0;r<4;++r)p[r]=d.seed[t.v[r]];
            if(det(p)<0)std::swap(t.v[0],t.v[1]);
            d.cells.push_back(t);
            for(int r=0;r<4;++r){
                Tri f{t.v[(r+1)%4],t.v[(r+2)%4],t.v[(r+3)%4]};
                if(r&1)std::swap(f.v[1],f.v[2]);
                Face key{f.v[0],f.v[1],f.v[2]};
                std::sort(key.begin(),key.end());
                if(!outside.erase(key))outside.emplace(key,f);
            }
        }while(std::next_permutation(walk.begin(),walk.end()));
    }
    for(auto& it:outside){
        auto f=it.second;
        d.triangles.push_back(f);
        for(int i=0;i<3;++i)a.fixed.insert(edge(f.v[i],f.v[(i+1)%3]));
    }
    return a;
}

struct Entry {
    bool legal=true;
    int degree=0,votes=0,created=-1;
    double length2=0;
};
Mesh full(const Case& a,Options o){
    Mesh m;
    m.cells=a.d.cells;
    auto& x=m.vertices;
    const int nb=int(a.d.boundary.size());
    for(size_t i=0;i<a.h.size();++i)x.push_back({a.d.seed[i],a.h[i]});
    for(;;){
        std::map<Key,Entry> all;
        int nc=int(m.cells.size());
        vector<vector<Key>> candidates(nc);
        for(int id=0;id<nc;++id){
            auto t=m.cells[id];
            for(int i=1;i<4;++i)for(int j=0;j<i;++j){
                int u=t.v[i],v=t.v[j];
                Key e=edge(u,v);
                double r=ratio2(x[u],x[v]);
                if(a.fixed.count(e)||r<=o.max_ratio*o.max_ratio)continue;
                candidates[id].push_back(e);
                auto& row=all[e];
                ++row.degree;
                row.length2=len2(x[u].p,x[v].p);
                bool near=(u<nb||v<nb)&&r>1.8*1.8;
                double spacing=near?o.min_spacing:std::max(.575,o.min_spacing);
                double floor=std::max(o.quality,near?(r>=9?.033:0.):.035);
                auto next=cut_point(x.data(),e,nb);
                for(int z:t.v)if(z!=u&&z!=v&&ratio2(next,x[z])<spacing*spacing)row.legal=false;
                for(int replaced:{i,j}){
                    Point p[4];
                    for(int k=0;k<4;++k)p[k]=k==replaced?next.p:x[t.v[k]].p;
                    if(quality(p)<=floor)row.legal=false;
                }
            }
        }
        vector<Key> choice(nc);
        for(int i=0;i<nc;++i){
            double best=-1;
            for(auto e:candidates[i]){
                auto& r=all.at(e);
                if(r.legal&&(r.length2>best||(r.length2==best&&e<choice[i]))){
                    best=r.length2;
                    choice[i]=e;
                }
            }
            if(choice[i])++all.at(choice[i]).votes;
        }
        int add=0;
        for(auto& it:all)if(it.second.votes==it.second.degree)add+=it.second.degree;
        if(!add||m.stats.rounds>=o.max_rounds||nc+add>o.max_cells){
            m.stats.stop=!add?(all.empty()?Stop::satisfied:Stop::quality):
                         m.stats.rounds>=o.max_rounds?Stop::round_limit:Stop::cell_limit;
            m.stats.long_interior=int(all.size());
            return m;
        }
        ++m.stats.rounds;
        for(int i=0;i<nc;++i){
            Key k=choice[i];
            if(!k)continue;
            auto& row=all.at(k);
            if(row.votes!=row.degree)continue;
            if(row.created<0){
                row.created=int(x.size());++m.stats.splits;
                x.push_back(cut_point(x.data(),k,nb));
            }
            auto right=m.cells[i];
            for(int& v:m.cells[i].v)if(v==hi(k))v=row.created;
            for(int& v:right.v)if(v==lo(k))v=row.created;
            m.cells.push_back(right);
        }
    }
}
void compare(const Mesh& a,const Mesh& b){
    check(a.cells.size()==b.cells.size()&&a.vertices.size()==b.vertices.size(),"counts");
    check(a.stats.rounds==b.stats.rounds&&a.stats.splits==b.stats.splits,"split counts");
    check(a.stats.stop==b.stats.stop&&a.stats.long_interior==b.stats.long_interior,"stop / remaining edges");
    for(size_t i=0;i<a.cells.size();++i)
        check(std::equal(a.cells[i].v,a.cells[i].v+4,b.cells[i].v),"connectivity");
    for(size_t i=0;i<a.vertices.size();++i){
        auto p=a.vertices[i],q=b.vertices[i];
        check(p.p.x==q.p.x&&p.p.y==q.p.y&&p.p.z==q.p.z&&p.h==q.h,"coordinates or field");
    }
}
void subdivide(Domain& d){
    std::map<Key,int> fresh;
    auto mid=[&](int a,int b){
        auto it=fresh.emplace(edge(a,b),int(d.boundary.size()));
        if(it.second){
            auto p=d.boundary[a],q=d.boundary[b];
            d.boundary.push_back({.5*(p.x+q.x),.5*(p.y+q.y),.5*(p.z+q.z)});
        }
        return it.first->second;
    };
    std::vector<Tri> s;
    for(auto t:d.triangles){
        int a=t.v[0],b=t.v[1],c=t.v[2],u=mid(a,b),v=mid(b,c),w=mid(c,a);
        s.insert(s.end(),{{a,u,w},{w,v,c},{v,w,u},{u,b,v}});
    }
    std::reverse(d.boundary.begin(),d.boundary.end());
    for(auto& t:s)for(int& a:t.v)a=int(d.boundary.size())-1-a;
    d.triangles.swap(s);
}
void test_layers(Options o){
    for(int n:{1,2,4}){
        auto a=lattice(n,314+n);
        PreparedSeed seed(a.d.seed,a.d.cells);
        auto field=[](Point p){return .39+.01*p.x+.025*p.y+.007*p.z;};
        for(int i=0;i<int(a.h.size());++i)a.h[i]=field(a.d.seed[i]);
        o.max_cells=2000000;
        o.max_rounds=64;
        o.sweeps=0;
        for(int lev:{1,2}){
            subdivide(a.d);
            Plan plan(seed,a.d.boundary,a.d.triangles);
            check(plan.midpoint_levels()==lev,"uniform layer missing");
            auto m=plan.adapt(a.h,o);
            for(auto v:m.vertices)check(std::abs(v.h-field(v.p))<1.e-13,"layer field");
            check(m.stats.volume_drift<1.e-12,"layer volume");
            Options serial=o;
            serial.threads=1;
            serial.backend=Backend::cpu;
            compare(m,Plan(a.d).adapt(a.h,serial));
        }
    }
}

void concurrent_plan(){
    auto a=lattice(4,795);
    PreparedSeed seed(a.d.seed,a.d.cells);
    Plan p(seed,a.d.boundary,a.d.triangles);
    auto h=a.h;
    for(double& v:h)v*=1.3;
    auto left=std::async(std::launch::async,[&]{return p.adapt(a.h);});
    auto right=std::async(std::launch::async,[&]{return p.adapt(h);});
    compare(left.get(),Plan(a.d).adapt(a.h));
    compare(right.get(),Plan(a.d).adapt(h));
}
}
int main(int argc,char** argv)try{
    Options o;
    if(argc>1&&std::string(argv[1])=="cuda")o.backend=Backend::cuda;
    if(argc>2)o.threads=std::stoi(argv[2]);
    o.sweeps=0;
    int count=0;
    for(int n:{1,2,3,4,6})for(int variant=0;variant<4;++variant){
        auto c=lattice(n,1932+variant);
        o.max_rounds=variant==2?2:64;
        o.max_cells=variant==3?int(c.d.cells.size()*1.75):2000000;
        if(variant==1)std::fill(c.h.begin(),c.h.end(),.625);
        auto mesh=Plan(c.d).adapt(c.h,o);
        compare(mesh,full(c,o));
        check(mesh.stats.scanned<=mesh.stats.dense,"active list grew past dense scan");
        ++count;
    }
    test_layers(o);
    concurrent_plan();
    std::cout<<count<<" dense-reference cases, six midpoint hierarchies and concurrent plan reuse passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
