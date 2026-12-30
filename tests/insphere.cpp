#include "src/insphere.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace lamg;
using detail::sphere::classify;

int main() {
    // A right tetrahedron and the opposite cube corner are co-spherical.
    // Move a single coordinate one representable value to either side.
    for(int power : {-600, -120, 0, 90, 550}) {
        double v = std::ldexp(1.,power);
        Point a{0,0,0}, b{v,0,0}, c{0,v,0}, d{0,0,v};
        auto check = [&](Point e, int expected) {
            auto hit = classify(a,b,c,d,e);
            if(hit.side!=expected || classify(c,b,a,d,e).side!=-expected)
                throw std::logic_error("wrong sphere sign");
            if(!expected && !hit.slow)throw std::logic_error("missed tie");
        };
        check({v,v,v},0);
        check({v,v,std::nextafter(v,0.)},1);
        check({v,v,std::nextafter(v,2*v)},-1);
        check({.5*v,.5*v,.5*v},1);
        check({2*v,v,v},-1);
    }
    const double k=0x1p48;
    if(classify({k,k,k},{k+1,k,k},{k,k+1,k},{k,k,k+1},{k+1,k+1,k+1}).side)
        throw std::logic_error("translation changed a tie");
    std::cout << "in-sphere checks passed\n";
}

