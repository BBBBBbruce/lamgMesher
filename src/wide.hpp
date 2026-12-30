#pragma once
// Four incident cells per SIMD packet. Preserve both the original corner
// order in each determinant and the serial, four-at-a-time force reduction.
#include "place.hpp"
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__) && !defined(LAMG_SCALAR)
#include <immintrin.h>
#include <cstring>
namespace lamg::detail::wide {
inline bool available(){return __builtin_cpu_supports("avx2");}
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to=function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
using V=__m256d;
struct Q {V x,y,z;};
struct W {Q p;V h;};
inline V v(double a){return _mm256_set1_pd(a);}
inline Q repeated(Point p){return {v(p.x),v(p.y),v(p.z)};}
inline Q diff(Q a,Q b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V prod(Q a,Q b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline V squared(Q a,Q b){Q u=diff(a,b);return prod(u,u);}
inline Q normal(Q a,Q b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline V blend(V f,V t,V mask){return _mm256_blendv_pd(f,t,mask);}
inline Q select(Q f,Q t,V mask){return {blend(f.x,t.x,mask),blend(f.y,t.y,mask),blend(f.z,t.z,mask)};}
inline W select(W f,W t,V mask){return {select(f.p,t.p,mask),blend(f.h,t.h,mask)};}
inline V load(const Vertex& a){
    V r;
    static_assert(sizeof(Vertex)==sizeof(V));
    std::memcpy(&r,&a,sizeof(r));
    return r;
}
inline W gather(const Vertex* x,int a,int b,int c,int d){
    V pa=load(x[a]),pb=load(x[b]),pc=load(x[c]),pd=load(x[d]);
    V p=_mm256_unpacklo_pd(pa,pb),q=_mm256_unpackhi_pd(pa,pb);
    V r=_mm256_unpacklo_pd(pc,pd),s=_mm256_unpackhi_pd(pc,pd);
    return {{_mm256_permute2f128_pd(p,r,0x20),_mm256_permute2f128_pd(q,s,0x20),
             _mm256_permute2f128_pd(p,r,0x31)},_mm256_permute2f128_pd(q,s,0x31)};
}
inline V fold(W a,int count){
    V x=_mm256_unpacklo_pd(a.p.x,a.p.y),y=_mm256_unpackhi_pd(a.p.x,a.p.y);
    V z=_mm256_unpacklo_pd(a.p.z,a.h),w=_mm256_unpackhi_pd(a.p.z,a.h);
    V result=_mm256_permute2f128_pd(x,z,0x20);
    if(count>=2)result+=_mm256_permute2f128_pd(y,w,0x20);
    if(count>=3)result+=_mm256_permute2f128_pd(x,z,0x31);
    if(count>=4)result+=_mm256_permute2f128_pd(y,w,0x31);
    return result;
}
struct Block {Q p[4];V corner;};
struct Scores {V d,shape,guard;};
inline Scores scores(Q a,Q b,Q c,Q e){
    Q ab=diff(b,a),ac=diff(c,a),ae=diff(e,a);
    V d=prod(ab,normal(ac,ae));
    V l0=prod(ab,ab),l1=prod(ac,ac),l2=squared(c,b),l3=prod(ae,ae),l4=squared(e,b),l5=squared(e,c);
    V sum=l0+l1+l2+l3+l4+l5;
    V l=_mm256_max_pd(_mm256_max_pd(l0,l1),_mm256_max_pd(l2,l3));
    l=_mm256_max_pd(l,_mm256_max_pd(l4,l5));
    return {d,v(432)*d*d/(sum*sum*sum),d*d/(l*l*l)};
}
template<bool shape>
inline W force(W p,W a,V weight){
    Q u=diff(a.p,p.p);
    V h=(p.h+a.h)*v(.5),length=_mm256_sqrt_pd(prod(u,u));
    V dev=length-h;
    V k=shape?weight:weight*(h*h)/(h*h+v(16)*dev*dev);
    V m=k*(v(1)-v(shape?.65:.99)*(h/length));
    return {{u.x*m,u.y*m,u.z*m},k};
}
inline W plus(W a,W b){
    return {{a.p.x+b.p.x,a.p.y+b.p.y,a.p.z+b.p.z},a.h+b.h};
}
inline V minimum(V x){
    V p=_mm256_min_pd(x,_mm256_permute2f128_pd(x,x,1));
    return _mm256_min_pd(p,_mm256_permute_pd(p,5));
}
constexpr int blocks=16;
template<bool shape>
inline bool step(MoveMesh m,MoveStars stars,int i,Lookup field,double target_floor,int& hint){
    const int first=stars.begin[i],n=stars.begin[i+1]-first;
    if(n>4*blocks)return relax<shape>(m,stars,i,field,target_floor,hint);
    Block saved[blocks];
    const Vertex center=m.vertices[i];
    W start{repeated(center.p),v(center.h)};
    V sum=v(0),guard=v(1),worst=v(1);
    for(int off=0;off<n;off+=4){
        const int* links=stars.entries+first+off;
        int count=n-off;
        int a=links[0],b=count>=2?links[1]:a,c=count>=3?links[2]:a,d=count>=4?links[3]:a;
        Tet u=m.cells[a/4],w=m.cells[b/4],y=m.cells[c/4],z=m.cells[d/4];
        W p[4];
        for(int j=0;j<4;++j)p[j]=gather(m.vertices,u.v[j],w.v[j],y.v[j],z.v[j]);
        V corner=_mm256_setr_pd(a%4,b%4,c%4,d%4);
        saved[off/4]={{p[0].p,p[1].p,p[2].p,p[3].p},corner};
        Scores cur=scores(p[0].p,p[1].p,p[2].p,p[3].p);
        V weight=_mm256_sqrt_pd(cur.d);
        guard=_mm256_min_pd(cur.guard,guard);
        worst=_mm256_min_pd(cur.shape,worst);
        W r0=force<shape>(start,select(p[0],p[1],_mm256_cmp_pd(corner,v(0),_CMP_LE_OQ)),weight);
        W r1=force<shape>(start,select(p[1],p[2],_mm256_cmp_pd(corner,v(1),_CMP_LE_OQ)),weight);
        W r2=force<shape>(start,select(p[2],p[3],_mm256_cmp_pd(corner,v(2),_CMP_LE_OQ)),weight);
        sum+=fold(plus(plus(r0,r1),r2),count);
    }
    guard=minimum(_mm256_min_pd(guard,v(target_floor*target_floor)));
    worst=minimum(shape?worst:_mm256_min_pd(worst,v(.61*.61*.61)));
    alignas(32) double tmp[4];_mm256_store_pd(tmp,sum);
    Point delta=mul({tmp[0],tmp[1],tmp[2]},(shape?1.5:2.)/tmp[3]);
    for(int pass=0;pass<3;++pass){
        Point target=detail::plus(center.p,delta);
        delta=mul(delta,.5);
        Q dest=repeated(target);
        bool ok=true;
        for(int j=0;j<(n+3)/4;++j){
            const Block& r=saved[j];
            Q p[4];
            for(int k=0;k<4;++k)p[k]=select(r.p[k],dest,_mm256_cmp_pd(r.corner,v(k),_CMP_EQ_OQ));
            auto t=scores(p[0],p[1],p[2],p[3]);
            V reject=_mm256_or_pd(_mm256_cmp_pd(t.d,v(0),_CMP_NGT_UQ),
                         _mm256_or_pd(_mm256_cmp_pd(t.guard,guard,_CMP_LT_OQ),
                                      _mm256_cmp_pd(t.shape,worst,_CMP_LT_OQ)));
            if(_mm256_movemask_pd(reject)){ok=false;break;}
        }
        if(ok && move_to(m,i,target,field,hint))return true;
    }
    return false;
}
#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
}
#define LM_USE_WIDE 1
#endif
