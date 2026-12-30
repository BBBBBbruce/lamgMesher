// Tests of the fast host paths against the original binary64 decisions.
// The synthetic stars exercise a local arithmetic kernel in isolation.
// Topology and boundary agreement are tested by core.cpp and oracle.cpp.
#include "src/wide.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>

using namespace lamg;
using namespace lamg::detail;
namespace {
void check(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void thresholds(){
    std::mt19937 rng(523);
    auto sample=[&](){return std::ldexp(.5+.5*rng()/rng.max(),int(rng()%2101)-1050);};
    int count=0,fast=0;
    for(int i=0;i<60000;++i){
        double a=sample(),b=sample();
        if(!std::isfinite(a) || !(b>0 && std::isfinite(b)))continue;
        double q=a/b;
        double tests[]={0.,.027,q,std::nextafter(q,0.),std::nextafter(q,INFINITY),
                        q*(1.-1.1e-12),q*(1.-.9e-12),sample()};
        for(double t:tests){
            check(below(a,b,t)==(q<t),"strict ratio mismatch");
            check(no_gain(a,b,t)==(q<=t),"inclusive ratio mismatch");
            fast+=separated(a,b,t);
            ++count;
        }
    }
    check(fast && fast!=count,"threshold coverage");
    std::cout<<count<<" threshold cases, "<<fast<<" separated\n";
}
#ifdef LM_USE_WIDE
template<bool shape>
int compare(const std::vector<Vertex>& source,const std::vector<Tet>& c,
            const std::vector<int>& ids,Lookup view,int initial,double floor){
    int begin[]={1,int(ids.size())};
    MoveStars stars{begin,ids.data()};
    auto a=source,b=source;
    int ha=initial,hb=initial;
    bool x=relax<shape>({a.data(),c.data()},stars,0,view,floor,ha);
    bool y=wide::step<shape>({b.data(),c.data()},stars,0,view,floor,hb);
    check(x==y && ha==hb,"placement decision or hint mismatch");
    check(!std::memcmp(a.data(),b.data(),sizeof(Vertex)*a.size()),"placement array mismatch");
    return x;
}
void vector_tests(){
    if(!wide::available()){std::cout<<"AVX2 unavailable, scalar dispatch\n";return;}
    std::mt19937 rng(20261230);
    auto u=[&](){return double(rng())/rng.max()-.5;};
    int calls=0,moved=0;
    for(int rep=0;rep<24;++rep)for(int count=1;count<=96;++count){
        double scale=std::ldexp(1.,int(rng()%81)-40);
        Point center={u()*scale,u()*scale,u()*scale};
        std::vector<Vertex> x{{center,.5*scale}};
        std::vector<Tet> c;
        std::vector<int> ids{-1}; // Deliberately unaligned star start.
        for(int j=0;j<count;++j){
            int index=int(x.size());
            for(int k=0;k<3;++k){
                Point p{u()*scale,u()*scale,u()*scale};
                x.push_back({plus(center,p),(.6+u())*scale});
            }
            Tet t{0,index,index+1,index+2};
            int q=rng()%4;
            std::swap(t.v[q],t.v[0]);
            Point p[4];
            for(int k=0;k<4;++k)p[k]=x[t.v[k]].p;
            if(det(p)<0)std::swap(t.v[(q+1)%4],t.v[(q+2)%4]);
            c.push_back(t);ids.push_back(j*4+q);
        }
        Basis b{{center.x-scale,center.y-scale,center.z-scale},
                {.2/scale,0,0},{0,.2/scale,0},{0,0,.2/scale}};
        Coeff h{.4*scale,.1*scale,.2*scale,.15*scale};
        unsigned offsets[]={0,1};int loc=0;
        Lookup field{{{0,0,0},{0,0,0},1},&b,&h,&loc,offsets};
        double floor=rep%2?.035:.06;
        moved+=compare<true>(x,c,ids,field,rep%3?0:-1,floor);
        moved+=compare<false>(x,c,ids,field,rep%2-1,floor);
        calls+=2;
    }
    check(moved && moved<calls,"not enough placement variation");
    std::cout<<calls<<" AVX2 and scalar comparisons, "<<moved<<" accepted\n";
}
#endif
}
int main()try{
    thresholds();
#ifdef LM_USE_WIDE
    vector_tests();
#else
    std::cout<<"Scalar-only build\n";
#endif
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
