#pragma once
#include "refine.hpp"

namespace lamg::detail {
#ifdef __CUDACC__
#define LM_SHARED __host__ __device__ inline
#else
#define LM_SHARED inline
#endif

LM_SHARED Point plus(Point a,Point b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
LM_SHARED Point mul(Point a,double b){return {a.x*b,a.y*b,a.z*b};}
struct Basis { Point p,dx,dy,dz; };
struct Coeff { double h,u,v,w; };
struct Lattice {
    Point origin,steps;
    int n;
    LM_SHARED int bin(double a,double b,double s)const{
        double t=(a-b)*s;
        return t<=0?0:t>=n-1?n-1:int(t);
    }
    LM_SHARED int key(int i,int j,int k)const{return (k*n+j)*n+i;}
    LM_SHARED int key(Point p)const{
        return key(bin(p.x,origin.x,steps.x),bin(p.y,origin.y,steps.y),bin(p.z,origin.z,steps.z));
    }
};

// Nonowning views are identical on the two backends. A hint saves a grid
// lookup, never extrapolates the sizing field across a seed face.
struct Lookup {
    Lattice lattice;
    const Basis* map;
    const Coeff* coeff;
    const int* cells;
    const unsigned* offsets;
    LM_SHARED double at(Point p,int i)const{
        const Basis& m=map[i];
        Point d=sub(p,m.p);
        double x=dot(m.dx,d),y=dot(m.dy,d),z=dot(m.dz,d);
        if(x < -1e-10||y < -1e-10||z < -1e-10||1-x-y-z < -1e-10)return -1;
        const Coeff& c=coeff[i];
        return c.h+x*c.u+y*c.v+z*c.w;
    }
    LM_SHARED double sample(Point p,int& hint)const{
        if(hint>=0){double a=at(p,hint);if(a>0)return a;}
        int k=lattice.key(p);
        for(unsigned j=offsets[k];j<offsets[k+1];++j){
            int i=cells[j];
            double a=at(p,i);
            if(a>0){hint=i;return a;}
        }
        return -1;
    }
};

// Prepared once from the seed. Coefficients and query hints belong to a
// single adaptation. A Plan is immutable, including during concurrent calls.
struct Grid {
    Lattice lattice;
    std::vector<Basis> map;
    std::vector<int> cells;
    std::vector<unsigned> offsets;
    std::vector<Tet> source;
    Grid(const std::vector<Point>& points,const std::vector<Tet>& tets,int workers);
    Lookup view(const std::vector<double>& h,std::vector<Coeff>& coeff)const{
        coeff.reserve(source.size());
        for(auto t:source){
            double a=h[t.v[0]];
            coeff.push_back({a,h[t.v[1]]-a,h[t.v[2]]-a,h[t.v[3]]-a});
        }
        return {lattice,map.data(),coeff.data(),cells.data(),offsets.data()};
    }
};
#undef LM_SHARED
}
