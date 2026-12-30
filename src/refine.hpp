#pragma once
#include "../lamg.hpp"
#include <cmath>
#include <stdexcept>
#ifdef __CUDACC__
#define LM_HD __host__ __device__
#else
#define LM_HD
#endif
namespace lamg::detail {
using Key = unsigned long long;
LM_HD inline Key edge(int a, int b) {
    if (a > b) { int t = a; a = b; b = t; }
    return (Key(a) << 32) | unsigned(b);
}
LM_HD inline int lo(Key k) { return int(k >> 32); }
LM_HD inline int hi(Key k) { return int(k & 0xffffffffu); }
LM_HD inline Point sub(Point a, Point b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
LM_HD inline Point cross(Point a, Point b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
LM_HD inline double dot(Point a, Point b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
LM_HD inline Vertex midpoint(Vertex a, Vertex b) {
    return {{(a.p.x+b.p.x)*.5,(a.p.y+b.p.y)*.5,(a.p.z+b.p.z)*.5},(a.h+b.h)*.5};
}
LM_HD inline double len2(Point a, Point b) {
    Point d = sub(a,b);
    return dot(d,d);
}
LM_HD inline double det(const Point* p) {
    return dot(sub(p[1],p[0]),cross(sub(p[2],p[0]),sub(p[3],p[0])));
}
LM_HD inline double quality(const Point* p) {
    double d = 0;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < i; ++j) {
        double l = len2(p[i],p[j]);
        if (l > d) d = l;
    }
    return d > 0 ? det(p)/(d*::sqrt(d)) : 0;
}
LM_HD inline bool fixed_edge(Key key, const Key* fixed, int n) {
    int start = 0;
    while (start < n) {
        int m = start + (n-start)/2;
        if (fixed[m] == key) return true;
        if (fixed[m] < key) start = m+1;
        else n = m;
    }
    return false;
}
LM_HD inline double ratio2(Vertex a, Vertex b) {
    double h = .5*(a.h+b.h);
    return len2(a.p,b.p)/(h*h);
}
// An edge with one constrained endpoint keeps a slightly longer segment
// on the surface side. The free-side segment has length >= 1.25 h(mid)
// whenever a split is shifted. The original target h is left unchanged.
LM_HD inline Vertex cut_point(const Vertex* x,Key k,int nb) {
    Vertex a=x[lo(k)],b=x[hi(k)];
    if(lo(k)>=nb || hi(k)<nb)return midpoint(a,b);
    double r=ratio2(a,b);
    if(r<=6.25)return midpoint(a,b);
    double t=.5-1.25/::sqrt(r);
    if(t<=0)return midpoint(a,b);
    t=.5+(t<.10?t:.10);
    return {{a.p.x*(1-t)+b.p.x*t,a.p.y*(1-t)+b.p.y*t,a.p.z*(1-t)+b.p.z*t},a.h*(1-t)+b.h*t};
}
LM_HD inline bool child_ok(const Point& a,const Point& b,const Point& c,const Point& d,
                           int replaced,const Point& cut,double floor){
    Point p[]={replaced==0?cut:a,replaced==1?cut:b,replaced==2?cut:c,replaced==3?cut:d};
    return quality(p)>floor;
}
// The maximum length over both halves of a midpoint split is the longest
// uncut edge. Convexity bounds the two spokes, and the triangle inequality
// bounds both half edges. Both signed volumes halve. Compute these two
// possible normalized determinants once for all six candidate cuts.
struct SplitScreen {
    double longest,second,quarter_det2;
};
LM_HD inline SplitScreen screen(Tet t,const Vertex* x) {
    Point p[]={x[t.v[0]].p,x[t.v[1]].p,x[t.v[2]].p,x[t.v[3]].p};
    double a=0,b=0;
    for(int i=1;i<4;++i)for(int j=0;j<i;++j){
        double u=len2(p[i],p[j]);
        if(u>a){b=a;a=u;}else if(u>b)b=u;
    }
    // Use explicit child tests for extreme coordinate offsets. This
    // fast path only decides comparisons separated from the threshold.
    double center=0;
    for(auto v:p){
        double r=dot(v,v);
        if(r>center)center=r;
    }
    if(!(a>0&&b>0) || center>a*1.e10)return {0,0,-1};
    double d=det(p)*.5;
    return {a,b,d*d};
}

// Preserve the reference division near a threshold. The target bounds
// checked by Plan guarantee a finite and nonzero squared average length.
LM_HD inline bool too_short(Vertex a,Vertex b,double threshold){
    double h=.5*(a.h+b.h),q=h*h,d=len2(a.p,b.p);
    double t=q*threshold;
    if(d<t*(1.-1.e-12))return true;
    if(d>t*(1.+1.e-12))return false;
    return d/q<threshold;
}
LM_HD inline bool safe_cut(const Tet& t,int i,int j,const Vertex* x,int nb,
                           double size_ratio2,double length2,SplitScreen bounds,const Options& opt){
    int vi=t.v[i],vj=t.v[j];
    bool anchored=(vi<nb || vj<nb) && size_ratio2>1.8*1.8;
    double floor=opt.quality;
    if(!anchored && floor<.035)floor=.035;
    else if(size_ratio2>=9 && floor<.033)floor=.033;
    bool shifted=(vi<nb)!=(vj<nb) && size_ratio2>6.25;
    double l=length2==bounds.longest ? bounds.second : bounds.longest;
    double upper=l*l*l;
    double lower=(floor-1.e-8)*(floor-1.e-8)*upper;
    double higher=(floor+1.e-8)*(floor+1.e-8)*upper;
    bool safe=floor>1.e-8 && bounds.quarter_det2>0 && upper>0 && upper<=1.e300;
    // For a biased cut the volume fractions are between 0.4 and
    // 0.6. An old uncut edge of length sqrt(l) remains in one half.
    // The longest new edge is at most max(sqrt(l),0.6*length).
    bool guaranteed=safe && (shifted ? (bounds.quarter_det2*.64>higher && l>=.361*length2)
                                      : bounds.quarter_det2>higher);
    if(safe && bounds.quarter_det2*(shifted?1.44:1.)<lower)return false;
    Vertex v=shifted ? cut_point(x,edge(vi,vj),nb) : midpoint(x[vi],x[vj]);
    int a=i==1?2:j==0?1:0;
    int b=6-i-j-a;
    double spacing=anchored || opt.min_spacing>=.575 ? opt.min_spacing : .575;
    double spacing2=spacing*spacing;
    if(too_short(v,x[t.v[a]],spacing2) || too_short(v,x[t.v[b]],spacing2))return false;
    if(guaranteed)return true;
    Point u=x[t.v[0]].p,w=x[t.v[1]].p,y=x[t.v[2]].p,z=x[t.v[3]].p;
    return child_ok(u,w,y,z,i,v.p,floor) && child_ok(u,w,y,z,j,v.p,floor);
}

// Each cell has six candidate bits, six local vetoes and a dirty bit.
// Once an unchanged tetrahedron has no legal cut, its edges can never
// split. All cells sharing these edges may drop them, including children
// that inherit them. Only edges incident to a new vertex can be new.
using Mask=unsigned;
constexpr Mask all_edges=63u, dirty=1u<<12;
struct Active { int cell; Mask mask; };
struct Choices { int slot[6]; };
struct Counts { int nodes,cells,active; };
LM_HD inline Counts add(Counts a,Counts b) {
    return {a.nodes+b.nodes,a.cells+b.cells,a.active+b.active};
}
LM_HD inline unsigned hash(Key key) {
    return unsigned(((key^(key>>23))*0x9e3779b97f4a7c15ULL)>>32);
}
LM_HD inline Mask touches(int corner) {
    return corner==0 ? 11u : corner==1 ? 21u : corner==2 ? 38u : 56u;
}
LM_HD inline Mask examine(Tet t,const Vertex* x,const Key* fixed,int nf,int nb,
                           const Options& opt,Mask mask) {
    if(!(mask&dirty))return mask;
    unsigned bit=1;
    Mask next=0;
#ifdef __CUDA_ARCH__
    SplitScreen bounds=screen(t,x);
#else
    SplitScreen bounds{};
#endif
    for(int i=1;i<4;++i)for(int j=0;j<i;++j,bit*=2) {
        int a=t.v[i],b=t.v[j];
        if(!(mask&bit))continue;
        double l=len2(x[a].p,x[b].p);
        double h=.5*(x[a].h+x[b].h);
        if(l<opt.max_ratio*opt.max_ratio*(h*h)*(1.-1.e-12))continue;
        double r2=l/(h*h);
        if(!(r2>opt.max_ratio*opt.max_ratio))continue;
        if(a<nb&&b<nb&&fixed_edge(edge(a,b),fixed,nf))continue;
#ifndef __CUDA_ARCH__
        if(!next)bounds=screen(t,x);
#endif
        next|=bit;
        if(!safe_cut(t,i,j,x,nb,r2,l,bounds,opt))next|=bit<<6;
    }
    return next;
}
template<class Table>
LM_HD inline int propose(Active& item,const Tet* cells,const Vertex* x,const Key* fixed,
                         int nf,int nb,const Options& opt,Table table,Choices& list,int new_since) {
    Tet t=cells[item.cell];
    unsigned m=item.mask=examine(t,x,fixed,nf,nb,opt,item.mask);
    bool terminal=(m&all_edges&~(m>>6))==0;
    int count=0,added=0;
    unsigned bit=1;
    for(int i=1;i<4;++i)for(int j=0;j<i;++j,bit*=2)if(m&bit) {
        auto k=edge(t.v[i],t.v[j]);
        bool first=false;
        list.slot[count++]=table.insert(k,terminal?2:int((m&(bit<<6))!=0),first);
        added+=int(first && hi(k)>=new_since);
    }
    return added;
}

// A dissent casts vote -1. A nonnegative minimum identifies the unique
// owner, with ties broken by order in the compacted array.
template<class Table>
LM_HD inline int choose(Active& item,int i,const Choices& list,Table table,const Vertex* x) {
    int best=-1;double score=-1;Key winner=0;
    unsigned bits=item.mask&all_edges;
    for(int j=0;bits;++j) {
        int s=list.slot[j];
        unsigned bit=bits&-bits;
        bits^=bit;
        int veto=table.flags(s);
        if(veto&2)item.mask&=~(bit|(bit<<6));
        if(veto)continue;
#ifndef __CUDA_ARCH__
        if(best<0){best=s;continue;}
        if(score<0){
            winner=table.key(best);
            score=len2(x[lo(winner)].p,x[hi(winner)].p);
        }
#endif
        Key k=table.key(s);
        double d=len2(x[lo(k)].p,x[hi(k)].p);
        // A losing edge receives its dissent as soon as the local
        // comparison is decided. Only the final winner can be accepted.
        if(d>score||(d==score&&k<winner)) {
            if(best>=0)table.vote(best,-1);
            best=s;score=d;winner=k;
        }else table.vote(s,-1);
    }
    if(best>=0)table.vote(best,i);
    return best;
}
template<class Table>
LM_HD inline Counts count(int i,Active a,int best,Table table) {
    int owner=best<0?-1:table.owner(best);
    return {int(i==owner),int(owner>=0),int((a.mask&all_edges)!=0)};
}
template<class Table,class Offset>
LM_HD inline void commit(int i,Active item,int best,Table table,Vertex* x,Tet* cells,
                          Counts old,Offset offset,Active* next,int kept,int nb) {
    if(!(item.mask&all_edges))return;
    auto dest=offset[i];
    int owner=best<0?-1:table.owner(best);
    if(owner<0){next[dest.active]=item;return;}
    Key k=table.key(best);
    int a=lo(k),b=hi(k),m=old.nodes+offset[owner].nodes;
    if(i==owner)x[m]=cut_point(x,k,nb);
    Tet left=cells[item.cell],right=left;
    Mask lm=dirty|(item.mask&all_edges),rm=lm;
    for(int j=0;j<4;++j){
        if(left.v[j]==b){left.v[j]=m;lm|=touches(j);}
        if(right.v[j]==a){right.v[j]=m;rm|=touches(j);}
    }
    cells[item.cell]=left;
    cells[old.cells+dest.cells]=right;
    next[dest.active]={item.cell,lm};
    next[kept+dest.cells]={old.cells+dest.cells,rm};
}

inline bool finish(Stats& stats, Options opt, int cells, Counts batch, int pending) {
    if (batch.cells == 0) stats.stop = pending ? Stop::quality : Stop::satisfied;
    else if (stats.rounds >= opt.max_rounds) stats.stop = Stop::round_limit;
    else if (batch.cells > opt.max_cells-cells) stats.stop = Stop::cell_limit;
    else {
        ++stats.rounds;
        stats.splits += batch.nodes;
        return false;
    }
    stats.long_interior = pending;
    return true;
}
void improve(Mesh&, int nb, const Grid&,
             const std::vector<double>&, const std::vector<Key>&, const std::vector<Tri>&,
             long double volume6, Options);
void cpu_refine(Mesh&, const std::vector<Key>&, int, Options);
void cuda_refine(Mesh&, const std::vector<Key>&, int, Options);
}
#undef LM_HD
