// Compare the accelerated screen with constructing both children directly.
// Exercise biased cuts, thresholds one ULP apart and translated geometry.
#include "src/refine.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
using namespace lamg;
using namespace lamg::detail;

int main()try{
    std::mt19937 gen(55278);
    auto random=[&](){return double(gen())/gen.max();};
    int total=0,passed=0;
    for(int k=0;k<40000;++k){
        auto scale=std::ldexp(1.,int(gen()%129)-64);
        double offset=k%9==0?1.e7:k%5==0?1.e4:0.;
        double flat=k%11==0?.01:1.;
        Vertex v[4];
        for(auto& a:v)a={{(random()+offset)*scale,(random()-offset)*scale,
                           (random()*flat+offset)*scale},(.04+.4*random())*scale};
        Point p[]{v[0].p,v[1].p,v[2].p,v[3].p};
        if(det(p)<0){std::swap(v[1],v[2]);std::swap(p[1],p[2]);}
        if(quality(p)<1.e-7)continue;
        int nb=int(gen()%5);
        Tet t{0,1,2,3};
        auto estimate=screen(t,v);
        for(int i=1;i<4;++i)for(int j=0;j<i;++j){
            double r=ratio2(v[i],v[j]);
            if(r<1.)continue;
            auto m=cut_point(v,edge(i,j),nb);
            double lower=1.;
            for(int a:{i,j}){
                auto old=p[a];p[a]=m.p;lower=std::min(lower,quality(p));p[a]=old;
            }
            double spoke=1.e100;
            for(int l=0;l<4;++l)if(l!=i&&l!=j)spoke=std::min(spoke,ratio2(v[l],m));
            for(int mode=0;mode<5;++mode){
                Options o;
                if(mode==1)o.quality=std::nextafter(lower,0.);
                if(mode==2)o.quality=std::nextafter(lower,1.);
                if(mode==3)o.min_spacing=std::min(1.,std::sqrt(spoke));
                if(mode==4)o.quality=.015+.18*random();
                bool anchored=(i<nb||j<nb)&&r>1.8*1.8;
                double floor=std::max(o.quality,anchored?(r>=9?.033:0.):.035);
                double h=anchored?o.min_spacing:std::max(o.min_spacing,.575);
                bool direct=lower>floor && spoke>=h*h;
                bool quick=safe_cut(t,i,j,v,nb,r,len2(v[i].p,v[j].p),estimate,o);
                if(direct!=quick){
                    std::cerr<<k<<" edge "<<i<<' '<<j<<" rule "<<mode<<" floor "<<floor<<" q "<<lower<<'\n';
                    throw std::runtime_error("split screen differs from direct children");
                }
                ++total;
                passed+=direct;
            }
        }
    }
    if(!passed||passed==total)throw std::runtime_error("missing class");
    std::cout<<total<<" split decisions agree with direct tests ("<<passed<<" permitted)\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
