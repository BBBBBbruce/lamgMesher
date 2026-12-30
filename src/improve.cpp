#include "index.hpp"
#include "place.hpp"
#include "wide.hpp"
#include <algorithm>
#include <array>
#include <numeric>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace lamg::detail {
namespace {
void require(bool valid, const char* msg) { if (!valid) throw std::invalid_argument(msg); }

#include "stars.hpp"
#include "reconnect.hpp"
#include "contract.hpp"
// Independent sets have no common tetrahedron. Color by ascending ID.
// All decisions within one color read only neighbors from other colors.
std::vector<std::vector<int>> wide_colors(const Mesh& m,const Stars& s,int nb) {
    std::vector<int> color(m.vertices.size(),-1),seen;
    std::vector<std::vector<int>> groups;
    for (int i=nb;i<int(color.size());++i) {
        for (int q=s.begin[i];q<s.begin[i+1];++q)
            for (int a:m.cells[s.entries[q]/4].v)
                if (color[a]>=0) seen[color[a]]=i;
        int slot=0;
        while (slot<int(seen.size()) && seen[slot]==i) ++slot;
        if (slot==int(seen.size())) { groups.emplace_back(); seen.push_back(-1); }
        groups[slot].push_back(i);
        color[i]=slot;
    }
    return groups;
}
// One bit per color on each incident tetrahedron. The slow path has
// no limit on valence or on the number of required colors.
std::vector<std::vector<int>> colors(const Mesh& m,const Stars& s,int nb){
    std::vector<unsigned short> blocked(m.cells.size());
    std::vector<std::vector<int>> groups;
    for(int i=nb;i<int(m.vertices.size());++i){
        unsigned taken=0;
        int start=s.begin[i],end=s.begin[i+1];
        for(int q=start;q<end;++q)taken|=blocked[s.entries[q]/4];
        unsigned first=(taken+1)&~taken;
        if(first>std::numeric_limits<unsigned short>::max())return wide_colors(m,s,nb);
        int slot=0;
#if defined(__GNUC__) || defined(__clang__)
        slot=__builtin_ctz(first);
#else
        while((1u<<slot)!=first)++slot;
#endif
        if(slot==int(groups.size()))groups.emplace_back();
        groups[slot].push_back(i);
        for(int q=start;q<end;++q)blocked[s.entries[q]/4]|=first;
    }
    return groups;
}

#include "validate.hpp"
}

void improve(Mesh& m,int nb,const Grid& grid,
             const std::vector<double>& h,const std::vector<Key>& fixed,const std::vector<Tri>& shell,
             long double volume,Options opt) {
#ifndef _OPENMP
    require(opt.threads==1,"multithreading needs OpenMP");
#endif
    double min_guard=opt.quality;
    opt.quality=std::max(.035,opt.quality);
    Stars s; s.reset(m,opt.threads);
    bool changed=false;
    if(m.stats.splits && opt.sweeps && opt.short_ratio>0 && m.stats.stop!=Stop::cell_limit && m.stats.stop!=Stop::round_limit) {
        m.stats.contractions=contract(m,s,nb,opt);
        if(m.stats.contractions){
            changed=true;
            s.reset(m,opt.threads);
        }
    }
    std::vector<unsigned char> changed_stars;
    if(m.stats.splits && opt.sweeps && m.stats.stop!=Stop::cell_limit && m.stats.stop!=Stop::round_limit)
        for(int i=0;i<opt.exchanges;++i) {
            int flips=reconnect(m,s,opt,nb,changed_stars);
            if(!flips)break;
            m.stats.exchanges+=flips;
            changed=true;
            s.reset(m,opt.threads);
        }
    opt.quality=min_guard;
    std::vector<Coeff> coeff;
    Lookup field=grid.view(h,coeff);
    std::vector<int> hints(m.vertices.size(),changed?0:-1);
    if (opt.sweeps && m.stats.stop!=Stop::cell_limit && m.stats.stop!=Stop::round_limit) {
        auto batches=colors(m,s,nb);
        int accepted=0;
#ifdef LAMG_CUDA
        if(opt.backend==Backend::cuda && opt.device_placement){
            accepted=cuda_place(m,s.begin.data(),s.entries.get(),grid,coeff,hints,batches,opt);
            m.stats.placed_on_device=true;
        }else
#endif
        {
#ifdef LM_USE_WIDE
            const bool vectorize=wide::available();
#endif
            MoveMesh mesh{m.vertices.data(),m.cells.data()};
            MoveStars stars{s.begin.data(),s.entries.get()};
#pragma omp parallel num_threads(opt.threads) if(opt.threads>1) reduction(+:accepted)
            {
                for(int sweep=0;sweep<opt.sweeps+int(opt.polish);++sweep){
                    for(const auto& group:batches){
#pragma omp for schedule(dynamic,32)
                        for(int k=0;k<int(group.size());++k){
                            int i=group[k];
#ifdef LM_USE_WIDE
                            if(vectorize && sweep!=opt.sweeps){
                                double threshold=larger(.035,opt.quality);
                                accepted+=sweep==0?wide::step<true>(mesh,stars,i,field,threshold,hints[i])
                                                  :wide::step<false>(mesh,stars,i,field,threshold,hints[i]);
                                continue;
                            }
#endif
                            accepted+=place(mesh,stars,i,field,hints[i],opt,sweep);
                        }
                    }
                }
            }
        }
        m.stats.moves=accepted;
    }
    validate(m,s,field,hints,nb,fixed,shell,volume,opt);
    if (m.stats.stop!=Stop::cell_limit && m.stats.stop!=Stop::round_limit)
        m.stats.stop=m.stats.long_interior?Stop::quality:Stop::satisfied;
}
}
