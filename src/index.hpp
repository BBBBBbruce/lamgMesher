#pragma once
#include "refine.hpp"
#include <cstring>

namespace lamg::detail {
// Flat open-addressed tables. Coordinates are finite and compared exactly.
// Convert either signed zero to the same hash, without type punning.
inline Key mix(Key a) {
    a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
    a=(a^(a>>27))*0x94d049bb133111ebULL;
    return a^(a>>31);
}
inline Key bits(double a) {
    if(a==0)return 0;
    Key result;
    static_assert(sizeof(a)==sizeof(result));
    std::memcpy(&result,&a,sizeof(a));
    return result;
}
inline unsigned point_hash(Point p) {
    return unsigned(mix(bits(p.x)+bits(p.y)*0x9e3779b97f4a7c15ULL+bits(p.z)*0xc2b2ae3d27d4eb4fULL));
}
inline bool same(Point a,Point b) {
    return a.x==b.x && a.y==b.y && a.z==b.z;
}
inline bool finite(Point a) {
    return std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z);
}
inline unsigned mask_at_least(size_t n) {
    unsigned size=1;
    while(size<n)size*=2;
    return size-1;
}
template<class Array>
class PointIndex {
    const Array& data;
    unsigned mask;
    std::vector<int> table;
    static Point pos(Point x){return x;}
    static Point pos(Vertex x){return x.p;}
    unsigned slot(Point p)const{
        unsigned i=point_hash(p)&mask;
        while(table[i]>=0 && !same(pos(data[table[i]]),p))i=(i+1)&mask;
        return i;
    }
public:
    explicit PointIndex(const Array& input):data(input),mask(mask_at_least(2*input.size())),table(mask+1,-1){
        for(int i=0;i<int(input.size());++i){
            Point p=pos(data[i]);
            if(!finite(p))throw std::invalid_argument("nonfinite vertex");
            int& index=table[slot(p)];
            if(index>=0)throw std::invalid_argument("coincident vertices");
            index=i;
        }
    }
    int find(Point p)const{return table[slot(p)];}
};
}
