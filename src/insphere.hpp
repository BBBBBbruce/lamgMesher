#pragma once
#include "refine.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace lamg::detail::sphere {

// The input is binary64. The slow path converts the five original points
// to integers on their common dyadic lattice before subtracting. In particular,
// it does not make a rounded floating-point difference into an exact one.
// This small signed integer type needs only +, - and multiplication.
namespace exact {
using Word = std::uint32_t;
using Pair = std::uint64_t;
struct Integer {
    int sign = 0;
    std::vector<Word> limbs;
    void trim() {
        while(!limbs.empty() && limbs.back()==0) limbs.pop_back();
        if(limbs.empty()) sign=0;
    }
    void assign(Pair bits,int shift) {
        const int e=int((bits>>52)&2047);
        Pair m=(bits&((Pair(1)<<52)-1)) | (Pair(e!=0)<<52);
        if(!m) return;
        sign=(bits>>63) ? -1 : 1;
        int k=std::max(1,e)-shift;
        limbs.assign(k/32,0);
        int r=k%32;
        limbs.push_back(Word(m<<r));
        limbs.push_back(Word((m<<(r))>>32));
        if(r) limbs.push_back(Word(m>>(64-r)));
        trim();
    }
    Word operator[](size_t i) const {return i<limbs.size()?limbs[i]:0;}
};
inline int compare(const Integer& a,const Integer& b) {
    if(a.limbs.size()!=b.limbs.size())return a.limbs.size()<b.limbs.size()?-1:1;
    for(size_t n=a.limbs.size();n>0;--n)
        if(a[n-1]!=b[n-1])return a[n-1]<b[n-1]?-1:1;
    return 0;
}
inline Integer add(const Integer& a,const Integer& b,int sign) {
    if(!b.sign)return a;
    if(!a.sign){Integer r=b;r.sign*=sign;return r;}
    Integer out;
    if(a.sign==sign*b.sign){
        size_t n=std::max(a.limbs.size(),b.limbs.size());
        out.sign=a.sign;
        out.limbs.resize(n);
        Pair carry=0;
        for(size_t i=0;i<n;++i){
            Pair t=Pair(a[i])+b[i]+carry;
            out.limbs[i]=Word(t);
            carry=t>>32;
        }
        if(carry)out.limbs.push_back(Word(carry));
    } else {
        int cmp=compare(a,b);
        if(!cmp)return out;
        const auto& x=cmp>0?a:b;
        const auto& y=cmp>0?b:a;
        out.sign=cmp*a.sign;
        out.limbs.resize(x.limbs.size());
        Pair borrow=0;
        for(size_t i=0;i<x.limbs.size();++i) {
            Pair sub=Pair(y[i])+borrow;
            out.limbs[i]=Word(Pair(x[i])-sub);
            borrow=Pair(x[i])<sub;
        }
        out.trim();
    }
    return out;
}
inline Integer operator+(const Integer& a,const Integer& b){return add(a,b,1);}
inline Integer operator-(const Integer& a,const Integer& b){return add(a,b,-1);}
inline Integer operator*(const Integer& a,const Integer& b) {
    Integer out;
    if(!a.sign||!b.sign)return out;
    out.sign=a.sign*b.sign;
    out.limbs.assign(a.limbs.size()+b.limbs.size(),0);
    for(size_t i=0;i<a.limbs.size();++i) {
        if(!a[i])continue;
        Pair carry=0;
        for(size_t j=0;j<b.limbs.size();++j) {
            Pair z=Pair(a[i])*b[j]+carry+out.limbs[i+j];
            out.limbs[i+j]=Word(z);carry=z>>32;
        }
        out.limbs[i+b.limbs.size()]=Word(carry);
    }
    out.trim();
    return out;
}
using Vector=std::array<Integer,3>;
inline Vector cross_product(const Vector& a,const Vector& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline Integer inner(const Vector& a,const Vector& b){
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
inline int evaluate(const Point* p) {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(Pair));
    Pair bits[15];
    int shift=2046;
    for(int i=0;i<5;++i) {
        double v[3]{p[i].x,p[i].y,p[i].z};
        for(int j=0;j<3;++j){
            Pair& b=bits[3*i+j];
            std::memcpy(&b,&v[j],sizeof(b));
            int e=int((b>>52)&2047);
            if(e==2047)throw std::invalid_argument("nonfinite in-sphere input");
            if(b<<1)shift=std::min(shift,std::max(e,1));
        }
    }
    Vector v[5];
    for(int i=0;i<5;++i)for(int j=0;j<3;++j)v[i][j].assign(bits[3*i+j],shift);
    for(int i=0;i<4;++i)for(int j=0;j<3;++j)v[i][j]=v[i][j]-v[4][j];
    auto ab=cross_product(v[0],v[1]),cd=cross_product(v[2],v[3]);
    return (inner(v[0],v[0])*inner(cd,v[1])-inner(v[1],v[1])*inner(cd,v[0])
           +inner(v[2],v[2])*inner(ab,v[3])-inner(v[3],v[3])*inner(ab,v[2])).sign;
}
} // namespace exact

// det(b-a,c-a,d-a)>0. A positive result means e lies strictly inside.
// A conservative absolute filter uses the fifth power of the largest
// translated coordinate. Fall back for near ties and extreme scales.
struct Sign {
    int side;
    double score, scale5;
    bool slow;
};
inline Sign classify(Point a,Point b,Point c,Point d,Point e) {
    Point u=sub(a,e),v=sub(b,e),w=sub(c,e),z=sub(d,e);
    auto extent=[](Point k){return std::max({std::abs(k.x),std::abs(k.y),std::abs(k.z)});};
    double m=std::max({extent(u),extent(v),extent(w),extent(z)});
    double s=0,f=0;
    if(m>=0x1p-180 && m<=0x1p180){
        double sq=m*m;
        f=sq*sq*m;
        Point uv=cross(u,v),wz=cross(w,z);
        s=(dot(u,u)*dot(v,wz)-dot(v,v)*dot(u,wz))+
          (dot(w,w)*dot(z,uv)-dot(z,z)*dot(w,uv));
        if(std::abs(s)>0x1p-39*f)return {s>0?1:-1,s,f,false};
    }
    Point p[5]={a,b,c,d,e};
    return {exact::evaluate(p),s,f,true};
}
} // namespace lamg::detail::sphere
