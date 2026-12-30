#include "refine.hpp"
#include <algorithm>
#include <array>
#include <limits>
#include "index.hpp"
#include "field.hpp"
#include <numeric>
#include <exception>
#include <unordered_map>

namespace lamg {
using namespace detail;
namespace {
constexpr int max_count = 50000000;
constexpr double geometric_floor = 1e-10;
void need(bool ok, const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}
void check_count(size_t n) { need(n > 0 && n <= max_count,"invalid array size"); }
using XYZ = std::array<double,3>;
XYZ xyz(Point p) {
    need(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z),"nonfinite coordinate");
    return {p.x,p.y,p.z};
}
using Face = std::array<int,3>;
Face oriented(Tri t) {
    int j = int(std::min_element(t.v,t.v+3)-t.v);
    return {t.v[j],t.v[(j+1)%3],t.v[(j+2)%3]};
}
Key arrow(int a, int b) { return (Key(a)<<32) | unsigned(b); }
Tri face(Tet t, int opposite) {
    int a = t.v[(opposite+1)%4], b = t.v[(opposite+2)%4], c = t.v[(opposite+3)%4];
    return opposite%2 ? Tri{a,c,b} : Tri{a,b,c};
}
struct Hash {
    size_t operator()(Face a) const {
        return (size_t(a[0])*1000003u+a[1])*1000033u+a[2];
    }
};
// The target is a closed consistently oriented triangulation.
// A directed edge identifies a unique incident triangle.
struct Directed {
    struct Entry { int to, tri; };
    std::vector<int> begin;
    std::vector<Entry> entries;
    Directed(const std::vector<Tri>& t,int n,std::vector<Key>& fixed)
        :begin(n+1),entries(3*t.size()){
        for(auto tri:t)for(int v:tri.v){
            need(v>=0 && v<n,"invalid surface index");
            ++begin[v+1];
        }
        for(int i=0;i<n;++i){
            need(begin[i+1]>0,"unused surface vertex");
            begin[i+1]+=begin[i];
        }
        auto next=begin;
        for(int i=0;i<int(t.size());++i)for(int j=0;j<3;++j){
            int a=t[i].v[j],b=t[i].v[(j+1)%3];
            need(a!=b,"collapsed surface edge");
            entries[next[a]++]={b,i};
        }
        fixed.reserve(entries.size()/2);
        for(int i=0;i<n;++i){
            std::sort(entries.begin()+begin[i],entries.begin()+begin[i+1],
                      [](Entry a,Entry b){return a.to<b.to;});
            int last=-1;
            for(int k=begin[i];k<begin[i+1];++k){
                int v=entries[k].to;
                need(last!=v,"duplicate directed surface edge");
                last=v;
                if(i<v)fixed.push_back(edge(i,v));
            }
        }
        // A closed edge set can still pinch at a vertex. Its incident
        // triangles must form one cycle, with no second disconnected fan.
        for(int i=0;i<n;++i){
            int first=entries[begin[i]].to,v=first,degree=begin[i+1]-begin[i];
            for(int k=0;k<degree;++k){
                int face=find(i,v);
                need(face>=0,"open surface edge");
                auto f=t[face];
                int next=f.v[0]+f.v[1]+f.v[2]-i-v;
                need(find(v,i)>=0,"open surface edge");
                v=next;
                need(v!=first || k+1==degree,"disconnected surface vertex link");
            }
            need(v==first,"open surface vertex link");
        }
    }
    int find(int a,int b)const{
        int k=begin[a],end=begin[a+1];
        if(end-k<=16) {
            for(;k<end;++k)if(entries[k].to==b)return entries[k].tri;
        }else{
            auto it=std::lower_bound(entries.begin()+k,entries.begin()+end,b,
                                     [](Entry e,int v){return e.to<v;});
            if(it!=entries.begin()+end && it->to==b)return it->tri;
        }
        return -1;
    }
    int at(Key k)const{
        int i=find(lo(k),hi(k));need(i>=0,"unmatched directed edge");return i;
    }
};
struct Audit {
    std::vector<Tri> hull;
    double qmin = 1;
    long double volume6 = 0;
};
// The two uses of an interior face must have opposite winding. Signed
// incidence also detects coincident cells after orientation normalization.
template<class Position>
Audit inspect(const std::vector<Tet>& cells, int n, Position point, std::vector<int>* owner=nullptr) {
    // Store one signed incidence ID per face. On common seeds, a compact
    // oriented triple avoids random cell reads on every collision.
    // Keep a closed entry to reject a third tetrahedron on the same face.
    unsigned mask=mask_at_least(4*cells.size()+1);
    std::vector<int> table(mask+1);
    bool compact=n<=(1<<21) && cells.size()<=1000000;
    std::vector<Key> signature(compact?mask+1:0);
    auto decode=[&](int id){return face(cells[(id-1)/4],(id-1)%4);};
    std::vector<unsigned char> used(n);
    Audit result;
    for(int i=0;i<int(cells.size());++i){
        Tet t=cells[i];
        Point p[4];
        for(int j=0;j<4;++j){
            int v=t.v[j];
            need(v>=0 && v<n,"invalid tetrahedron index");
            used[v]=1;
            p[j]=point(v);
        }
        double q=quality(p);
        need(std::isfinite(q) && q>geometric_floor,"degenerate or inverted tetrahedron");
        result.qmin=std::min(result.qmin,q);
        result.volume6+=det(p);
        for(int j=0;j<4;++j){
            auto a=oriented(face(t,j));
            auto k=a;
            if(k[1]>k[2])std::swap(k[1],k[2]);
            unsigned slot=unsigned(mix(Hash{}(k)))&mask;
            if(compact){
                Key key=(Key(k[0])<<43)|(Key(k[1])<<22)|(Key(k[2])<<1)|Key(a[1]>a[2]);
                for(;;slot=(slot+1)&mask){
                    Key previous=signature[slot];
                    if(!previous){signature[slot]=key;table[slot]=4*i+j+1;break;}
                    if((previous^key)>1)continue;
                    int& z=table[slot];
                    need(z>0 && previous!=key,"nonmanifold or inconsistently oriented face");
                    z=-z;
                    break;
                }
                continue;
            }
            for(;;slot=(slot+1)&mask){
                int& z=table[slot];
                if(!z){z=4*i+j+1;break;}
                auto b=oriented(decode(std::abs(z)));
                if(a[0]!=b[0])continue;
                bool opposite=a[1]==b[2]&&a[2]==b[1];
                if(!opposite && a!=b)continue;
                need(z>0 && opposite,"nonmanifold or inconsistently oriented face");
                z=-z;
                break;
            }
        }
    }
    need(std::find(used.begin(),used.end(),0)==used.end(),"unused volume vertex");
    if(owner)owner->assign(4*cells.size(),-1);
    for(int id:table)if(id>0){
        if(owner)(*owner)[id-1]=int(result.hull.size());
        auto a=oriented(decode(id));
        result.hull.push_back({a[0],a[1],a[2]});
    }
    return result;
}
void verify(const Audit& a,const std::vector<Tri>& shell,const Directed& adj,long double v) {
    need(std::abs(a.volume6/v-1)<1e-9,"volume changed");
    need(a.hull.size()==shell.size(),"boundary triangle count changed");
    // inspect emitted each hull face once. Each oriented edge belongs to
    // one target triangle, so lookup plus equality of counts is sufficient.
    for(Tri t:a.hull){
        int i=adj.find(t.v[0],t.v[1]);
        need(i>=0 && oriented(shell[i])==oriented(t),"boundary triangulation changed");
    }
}

#include "layers.hpp"

// Recover the edge chains without relying on input node numbering or on
// the order in which a surface generator subdivided neighboring triangles.
struct ShellView {
    const std::vector<Point>& boundary;
    const std::vector<Tri>& triangles;
};
struct Patches {
    ShellView d;
    const Directed& adj;
    const PointIndex<std::vector<Point>>& nodes;
    // Each new midpoint belongs to at most one seed edge or child edge.
    // Only the non-seed boundary vertices can contribute entries.
    struct Cut { Key edge; int mid; };
    std::vector<Cut> cuts;
    unsigned mask;
    int capacity;
    std::vector<unsigned char> fence;
    std::vector<Tri> triangles;
    std::vector<int> begin;

    Patches(ShellView view,const Directed& graph,const PointIndex<std::vector<Point>>& points,int extra)
        :d(view),adj(graph),nodes(points),cuts(mask_at_least(2*size_t(extra)+2)+1),
         mask(unsigned(cuts.size()-1)),capacity(extra),fence(view.triangles.size()){
        triangles.reserve(view.triangles.size());
    }
    unsigned slot(Key k)const{
        unsigned i=unsigned(mix(k))&mask;
        while(cuts[i].edge && cuts[i].edge!=k)i=(i+1)&mask;
        return i;
    }
    int trace(int a, int b, int depth = 0) {
        int face_id=adj.find(a,b);
        if (face_id>=0) {
            auto f=d.triangles[face_id];
            int j=(a==f.v[0]?0:(a==f.v[1]?1:2));
            fence[face_id]|=1u<<j;
            return b;
        }
        need(depth < 30,"boundary chain too deep");
        auto p = d.boundary[a], q = d.boundary[b];
        int m = nodes.find({(p.x+q.x)*.5,(p.y+q.y)*.5,(p.z+q.z)*.5});
        need(m>=0 && m!=a && m!=b,
             "requested shell is missing a seed edge or its midpoint chain");
        Key k=edge(a,b);
        auto& cut=cuts[slot(k)];
        if(!cut.edge){
            need(capacity>0,"too many boundary cuts");
            --capacity;
            cut={k,m};
        }
        int next = trace(a,m,depth+1);
        trace(m,b,depth+1);
        return next;
    }
    template<class Bind> void collect(const std::vector<Tri>& coarse, Bind bind) {
        std::vector<int> starts,stack;
        starts.reserve(coarse.size());
        begin.reserve(coarse.size()+1);
        for (Tri f : coarse) {
            int next = trace(f.v[0],f.v[1]);
            starts.push_back(adj.at(arrow(f.v[0],next)));
            trace(f.v[1],f.v[2]);
            trace(f.v[2],f.v[0]);
        }
        std::vector<int> seen(d.triangles.size(),-1);
        for (int i = 0; i < int(coarse.size()); ++i) {
            auto f = coarse[i];
            begin.push_back(int(triangles.size()));
            stack.push_back(starts[i]);
            Point p = d.boundary[f.v[0]];
            Point u = sub(d.boundary[f.v[1]],p), v = sub(d.boundary[f.v[2]],p);
            Point normal = cross(u,v);
            double area2 = dot(normal,normal), sum = 0;
            while (!stack.empty()) {
                int id = stack.back();
                stack.pop_back();
                if (seen[id] == i) continue;
                need(seen[id] == -1,"surface patch crosses a seed edge");
                seen[id] = i;
                Tri t = d.triangles[id];
                triangles.push_back(t);
                Point o = d.boundary[t.v[0]];
                Point n = cross(sub(d.boundary[t.v[1]],o),sub(d.boundary[t.v[2]],o));
                double fraction = dot(n,normal)/area2;
                need(fraction > 0,"surface patch winding mismatch");
                sum += fraction;
                for (int j = 0; j < 3; ++j) {
                    int a = t.v[j], b = t.v[(j+1)%3];
                    Point r = sub(d.boundary[a],p);
                    double s = dot(cross(r,v),normal)/area2, z = dot(cross(u,r),normal)/area2;
                    need(std::abs(dot(r,normal)) <= 1e-11*std::sqrt(area2*std::max(dot(u,u),dot(v,v)))
                         && s >= -1e-10 && z >= -1e-10 && s+z <= 1+1e-10,
                         "target triangle is outside its seed face");
                    bind(a,f,s,z);
                    if (!(fence[id]&(1u<<j))) stack.push_back(adj.at(arrow(b,a)));
                }
            }
            need(std::abs(sum-1) < 1e-9,"incomplete surface patch");
        }
        begin.push_back(int(triangles.size()));
        need(std::find(seen.begin(),seen.end(),-1) == seen.end(),"unmatched surface patch");
    }

    // Interior neighbors independently obtain the same triangulation.
    // The only allowed cuts are on original shell edges or their children.
    void interior(Tri f, std::vector<Tri>& pieces) const {
        int pick = -1, mid = -1;
        double best = -1;
        Key tie = 0;
        for (int j = 0; j < 3; ++j) {
            int a = f.v[j], b = f.v[(j+1)%3];
            Key k = edge(a,b);
            if (a>=int(d.boundary.size()) || b>=int(d.boundary.size())) continue;
            const auto& cut=cuts[slot(k)];
            if (!cut.edge) continue;
            double r = len2(d.boundary[a],d.boundary[b]);
            if (r > best || (r == best && k < tie)) {
                pick = j;
                best = r;
                tie = k;
                mid = cut.mid;
            }
        }
        if (pick < 0) { pieces.push_back(f); return; }
        int a = f.v[pick], b = f.v[(pick+1)%3], c = f.v[(pick+2)%3];
        interior({a,mid,c},pieces);
        interior({mid,b,c},pieces);
    }
    void append(Tri f,int patch,std::vector<Tri>& pieces)const{
        if(patch<0)interior(f,pieces);
        else pieces.insert(pieces.end(),triangles.begin()+begin[patch],triangles.begin()+begin[patch+1]);
    }
};

// A fan from an existing corner is legal only if it sees every facet
// outside its own star. Otherwise use an interior point of the parent.
double fan_quality(int anchor, Point o, const std::vector<Tri>& pieces,
                   const std::vector<Point>& x) {
    double score = 1;
    for (auto f : pieces) {
        if (f.v[0] == anchor || f.v[1] == anchor || f.v[2] == anchor) continue;
        Point p[]{o,x[f.v[0]],x[f.v[1]],x[f.v[2]]};
        double q = quality(p);
        if (!(q > geometric_floor)) return 0;
        score = std::min(score,q);
    }
    return score;
}
}

namespace detail {
Grid::Grid(const std::vector<Point>& pts,const std::vector<Tet>& tets,int workers):source(tets){
    Point lo=pts[0],hi=pts[0];
    for(Point p:pts){
        lo={std::min(p.x,lo.x),std::min(p.y,lo.y),std::min(p.z,lo.z)};
        hi={std::max(p.x,hi.x),std::max(p.y,hi.y),std::max(p.z,hi.z)};
    }
    map.reserve(tets.size());
    for(auto t:tets){
        Point a=pts[t.v[0]],u=sub(pts[t.v[1]],a),v=sub(pts[t.v[2]],a),w=sub(pts[t.v[3]],a);
        double inv=1/dot(u,cross(v,w));
        Basis m{a,mul(cross(v,w),inv),mul(cross(w,u),inv),mul(cross(u,v),inv)};
        need(finite(m.dx)&&finite(m.dy)&&finite(m.dz),"unsupported seed scale");
        map.push_back(m);
    }

    struct Coord { int x,y,z; };
    struct Box { Coord a,b; };
    std::vector<Box> boxes;
    boxes.reserve(tets.size());
    int n=std::clamp(int(std::cbrt(tets.size())*1.35),2,56);
    // Bound memory on elongated or highly graded seeds. A coarser index
    // changes only the number of tests, never the containment criterion.
    for(;;){
        lattice={lo,{n/(hi.x-lo.x),n/(hi.y-lo.y),n/(hi.z-lo.z)},n};
        need(finite(lattice.steps),"unsupported seed extent");
        auto coord=[&](Point p)->Coord{
            auto d=lattice.steps;
            return {lattice.bin(p.x,lo.x,d.x),lattice.bin(p.y,lo.y,d.y),lattice.bin(p.z,lo.z,d.z)};
        };
        std::vector<Coord> indices;
        indices.reserve(pts.size());
        for(auto p:pts)indices.push_back(coord(p));
        size_t refs=0;
        boxes.clear();
        for(auto t:tets){
            Coord a=indices[t.v[0]],b=a;
            for(int j=1;j<4;++j){
                Coord p=indices[t.v[j]];
                a={std::min(a.x,p.x),std::min(a.y,p.y),std::min(a.z,p.z)};
                b={std::max(b.x,p.x),std::max(b.y,p.y),std::max(b.z,p.z)};
            }
            boxes.push_back({a,b});
            refs+=size_t(b.x-a.x+1)*(b.y-a.y+1)*(b.z-a.z+1);
        }
        if(refs<=std::max<size_t>(4096,64*tets.size()))break;
        n=(n+1)/2;
    }
    // One task owns each z slab. It sees seed boxes in increasing
    // order, including on cell faces with several valid lookup hits.
    const int slabs=std::min(n,workers);
    auto visit=[&](int slab,const Box& box,auto emit){
        int lower=std::max(box.a.z,n*slab/slabs);
        int upper=std::min(box.b.z+1,n*(slab+1)/slabs);
        for(int z=lower;z<upper;++z)
            for(int y=box.a.y;y<=box.b.y;++y){
                int base=lattice.key(0,y,z);
                for(int x=box.a.x;x<=box.b.x;++x)emit(base+x);
            }
    };
    offsets.resize(n*n*n+1);
#pragma omp taskloop grainsize(1) shared(boxes,visit) if(slabs>1)
    for(int part=0;part<slabs;++part)
        for(const auto& box:boxes)visit(part,box,[&](int k){++offsets[k+1];});
    std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
    cells.resize(offsets.back());
    auto next=offsets;
#pragma omp taskloop grainsize(1) shared(next,boxes,visit) if(slabs>1)
    for(int part=0;part<slabs;++part)
        for(int i=0;i<int(boxes.size());++i)
            visit(part,boxes[i],[&](int k){cells[next[k]++]=i;});
}
}

namespace detail {
struct Prepared {
    std::vector<Point> seed;
    std::shared_ptr<const Grid> grid;
    std::vector<Tri> hull;
    long double volume6=0;
    std::vector<int> patch; // indexed by 4 * seed cell + opposite corner
    std::vector<unsigned char> on_hull;
};
}

PreparedSeed::PreparedSeed(const std::vector<Point>& points,const std::vector<Tet>& cells,int limit,int workers) {
    need(workers>=1 && workers<=128,"invalid preparation team");
#ifndef _OPENMP
    need(workers==1,"multithreading needs OpenMP");
#endif
    check_count(points.size());
    check_count(cells.size());
    need(limit>=int(cells.size()) && limit<=max_count,"seed exceeds cell budget");
    PointIndex distinct(points);
    auto oriented_cells=cells;
    for(auto& t:oriented_cells){
        Point p[4];
        for(int j=0;j<4;++j){
            need(t.v[j]>=0 && t.v[j]<int(points.size()),"invalid seed connectivity");
            p[j]=points[t.v[j]];
        }
        if(det(p)<0)std::swap(t.v[0],t.v[1]);
    }
    auto state=std::make_shared<Prepared>();
    Audit original;
    std::exception_ptr topology_error,grid_error;
    // The seed has been range-checked and oriented. The incidence table
    // and interpolation grid now depend only on the same read-only input.
    // Exceptions cannot escape an OpenMP structured block.
    int team=cells.size()>=2048?std::min(workers,8):1;
#pragma omp parallel num_threads(team) if(team>1)
#pragma omp single
    {
#pragma omp task shared(original,oriented_cells,points,state,topology_error) if(team>1)
        {
            try {
                original=inspect(oriented_cells,int(points.size()),[&](int i){return points[i];},&state->patch);
            } catch(...) {topology_error=std::current_exception();}
        }
        try {
            state->seed=points;
            state->grid=std::make_shared<Grid>(points,oriented_cells,team);
        } catch(...) {grid_error=std::current_exception();}
#pragma omp taskwait
    }
    if(topology_error)std::rethrow_exception(topology_error);
    if(grid_error)std::rethrow_exception(grid_error);
    state->volume6=original.volume6;
    state->hull=std::move(original.hull);
    state->on_hull.resize(points.size());
    for(Tri f:state->hull)for(int id:f.v)state->on_hull[id]=1;
    state_=std::move(state);
}

Plan::Plan(const Domain& d,int limit,int workers)
    :Plan(PreparedSeed(d.seed,d.cells,limit,workers),d.boundary,d.triangles,limit){}

Plan::Plan(const PreparedSeed& prepared,const std::vector<Point>& boundary,
           const std::vector<Tri>& triangles,int limit) {
    need(bool(prepared.state_),"empty prepared seed");
    const auto& state=*prepared.state_;
    geometry_=state.grid;
    const auto& seed=geometry_->source;
    const auto& on_hull=state.on_hull;
    check_count(boundary.size());
    check_count(triangles.size());
    need(limit>=int(seed.size()) && limit<=max_count,"seed exceeds cell budget");
    nseed_=int(state.seed.size());
    nb_=int(boundary.size());
    volume6_=state.volume6;
    shell_=triangles;
    Directed adj(shell_,nb_,fixed_);
    PointIndex requested(boundary);
    Audit original{state.hull,1.,volume6_};
    std::vector<int> renumber(nseed_), inverse(nb_,-1);
    points_ = boundary;
    samples_.resize(nb_);
    for (int i = 0; i < nseed_; ++i) {
        int dst=requested.find(state.seed[i]);
        need((dst>=0) == on_hull[i],"incompatible seed and target vertices");
        if (on_hull[i]) {
            renumber[i] = dst;
            need(inverse[dst] < 0,"duplicate seed vertex");
            inverse[dst] = i;
        } else {
            renumber[i] = int(points_.size());
            points_.push_back(state.seed[i]);
            samples_.emplace_back();
        }
        samples_[renumber[i]] = {{i,i,i,i},{1,0,0,0}};
    }
    for (auto& f : original.hull) for (int& v : f.v) v = renumber[v];
    cells_.reserve(seed.size()+2*(shell_.size()>original.hull.size()?shell_.size()-original.hull.size():0));
    if(original.hull.size()==shell_.size() && std::find(inverse.begin(),inverse.end(),-1)==inverse.end()){
        // No patch search or second incidence pass is needed when the
        // oriented shell is exactly the seed shell after renumbering.
        verify(original,shell_,adj,volume6_);
        for(Tet t:seed){
            for(int& i:t.v)i=renumber[i];
            cells_.push_back(t);
        }
        return;
    }
    int levels=uniform_levels(original.hull,shell_,adj,boundary,requested);
    if(levels && build_layers(levels,nb_,limit,seed,renumber,requested,points_,samples_,cells_)){
        check_count(points_.size());
        PointIndex distinct_points(points_);
        verify(inspect(cells_,int(points_.size()),[&](int i){return points_[i];}),shell_,adj,volume6_);
        layers_=levels;
        return;
    }
    Patches patches{{boundary,triangles},adj,requested,int(std::count(inverse.begin(),inverse.end(),-1))};
    patches.collect(original.hull,[&](int i, Tri f, double s, double z) {
        if (inverse[i] >= 0) return;
        // Clamp roundoff at edges before constructing a convex combination.
        s = std::clamp(s,0.,1.);
        z = std::clamp(z,0.,1.-s);
        samples_[i] = {{inverse[f.v[0]],inverse[f.v[1]],inverse[f.v[2]],0},{1-s-z,s,z,0}};
    });

    std::vector<Tri> pieces;
    for (int id=0;id<int(seed.size());++id) {
        Tet t=seed[id],parent=t;
        for (auto& i : t.v) i = renumber[i];
        int count=0;
        for(int i:t.v)count+=i<nb_;
        if(count<2){cells_.push_back(t);need(int(cells_.size())<=limit,"required boundary subdivision exceeds cell budget");continue;}
        pieces.clear();
        for (int j = 0; j < 4; ++j) patches.append(face(t,j),state.patch[4*id+j],pieces);
        if (pieces.size() == 4) cells_.push_back(t);
        else {
            Point center{};
            int anchor = -1;
            double best = 0;
            for (int a : t.v) {
                Point p = points_[a];
                center.x += p.x*.25;
                center.y += p.y*.25;
                center.z += p.z*.25;
                double q = fan_quality(a,p,pieces,points_);
                if (q > best) { anchor = a; best = q; }
            }
            if (anchor < 0 || (best < .03 && fan_quality(-1,center,pieces,points_) > 2*best)) {
                anchor = int(points_.size());
                points_.push_back(center);
                samples_.push_back({parent,{.25,.25,.25,.25}});
            }
            for (auto f : pieces) {
                if (f.v[0] != anchor && f.v[1] != anchor && f.v[2] != anchor)
                    cells_.push_back({anchor,f.v[0],f.v[1],f.v[2]});
            }
        }
        need(int(cells_.size()) <= limit,"required boundary subdivision exceeds cell budget");
    }
    check_count(points_.size());
    PointIndex distinct_points(points_);
    verify(inspect(cells_,int(points_.size()),[&](int i){ return points_[i]; }),shell_,adj,volume6_);
}

Mesh Plan::adapt(const std::vector<double>& h, Options opt) const {
    need(opt.backend==Backend::cpu || opt.backend==Backend::cuda,"invalid backend");
    need(h.size() == size_t(nseed_),"one length per seed vertex required");
    for (double a : h) need(a > 1e-140 && a < 1e140,"invalid sizing field");
    need(opt.max_cells >= base_cells() && opt.max_cells <= max_count && opt.max_rounds >= 0,
         "invalid refinement budget");
    need(opt.max_ratio >= 1 && opt.max_ratio < 1e100 && opt.quality >= geometric_floor &&
         opt.quality < 1,"invalid refinement thresholds");
    need(opt.threads >= 1 && opt.threads <= 128 && opt.sweeps >= 0 && opt.sweeps <= 20 &&
         opt.min_spacing >= 0 && opt.min_spacing <= 1 &&
         opt.short_ratio >= 0 && opt.short_ratio <= 1 &&
         opt.exchanges >= 0 && opt.exchanges <= 8,"invalid host or placement options");
    Mesh m;
    m.cells = cells_;
    m.vertices.resize(points_.size());
    for (int i = 0; i < int(points_.size()); ++i) {
        const auto& a = samples_[i];
        double goal = 0;
        for (int j = 0; j < 4; ++j) goal += a.w[j]*h[a.input.v[j]];
        need(goal > 0,"missing boundary interpolation data");
        m.vertices[i] = {points_[i],goal};
    }
    for (Key k : fixed_)
        m.stats.long_boundary += ratio2(m.vertices[lo(k)],m.vertices[hi(k)]) > opt.max_ratio*opt.max_ratio;
    if (opt.backend == Backend::cpu) cpu_refine(m,fixed_,nb_,opt);
    else {
#ifdef LAMG_CUDA
        cuda_refine(m,fixed_,nb_,opt);
#else
        throw std::runtime_error("CUDA backend was not built");
#endif
    }
    m.stats.before_finish=m.stats.long_interior;
    improve(m,nb_,*geometry_,h,fixed_,shell_,volume6_,opt);
    for (int i=0;i<nb_;++i)
        need(xyz(m.vertices[i].p)==xyz(points_[i]),"boundary point moved");
    return m;
}
const char* name(Stop stop) {
    switch (stop) {
        case Stop::satisfied: return "interior_satisfied";
        case Stop::quality: return "guard_limited";
        case Stop::round_limit: return "round_limit";
        case Stop::cell_limit: return "cell_limit";
    }
    return "unknown";
}
}
