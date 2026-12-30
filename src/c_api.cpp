#include "../lamg_c.h"
#include "../lamg.hpp"
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <type_traits>

using namespace lamg;
struct lm_seed { PreparedSeed data; };
struct lm_plan { Plan data; };
struct lm_mesh { Mesh data; lm_stats info; };
namespace {
thread_local char error[512]={};
template<class T,class F> T* attempt(F fn) noexcept {
    error[0]='\0';
    try{return fn();}
    catch(const std::exception& e){std::snprintf(error,sizeof(error),"%s",e.what());}
    catch(...){std::snprintf(error,sizeof(error),"unknown meshing failure");}
    return nullptr;
}
template<class T> std::vector<T> copy_in(int32_t count,const void* data){
    static_assert(std::is_trivially_copyable_v<T>);
    if(!data || count<1 || count>50000000)throw std::invalid_argument("invalid buffer");
    std::vector<T> out(count);
    std::memcpy(out.data(),data,sizeof(T)*count);
    return out;
}
static_assert(sizeof(Point)==24 && sizeof(Tri)==12 && sizeof(Tet)==16 && sizeof(Vertex)==32);
static_assert(sizeof(double)==8 && sizeof(int)==4);
}
extern "C" {
int32_t lm_abi_version(){return 1;}
int32_t lm_has_cuda(){
#ifdef LAMG_CUDA
    return 1;
#else
    return 0;
#endif
}
const char* lm_error(){return error;}
lm_options lm_defaults(){
    Options o;
    return {int(o.backend),o.threads,o.sweeps,o.max_cells,o.max_rounds,o.exchanges,
            o.polish,o.device_placement,o.max_ratio,o.min_spacing,o.quality,o.short_ratio};
}
lm_seed* lm_prepare(int32_t n,const double* xyz,int32_t nc,const int32_t* cells,int32_t limit){
    return lm_prepare_threads(n,xyz,nc,cells,limit,1);
}
lm_seed* lm_prepare_threads(int32_t n,const double* xyz,int32_t nc,const int32_t* cells,
                            int32_t limit,int32_t workers){
    return attempt<lm_seed>([&]{
        if(nc>limit)throw std::invalid_argument("seed exceeds cell budget");
        return new lm_seed{PreparedSeed(copy_in<Point>(n,xyz),copy_in<Tet>(nc,cells),limit,workers)};
    });
}
lm_plan* lm_bind(const lm_seed* seed,int32_t nb,const double* b,int32_t nt,const int32_t* t,int32_t limit){
    return attempt<lm_plan>([&]{
        if(!seed)throw std::invalid_argument("null prepared seed");
        return new lm_plan{Plan(seed->data,copy_in<Point>(nb,b),copy_in<Tri>(nt,t),limit)};
    });
}
static lm_mesh* adapt_impl(const lm_plan* plan,int32_t n,const double* h,const lm_options* options,lm_delaunay_stats* report){
    return attempt<lm_mesh>([&]{
        if(!plan)throw std::invalid_argument("null plan");
        const lm_options p=options?*options:lm_defaults();
        if(p.backend!=LM_CPU && p.backend!=LM_CUDA)throw std::invalid_argument("bad backend");
        if((p.polish!=0 && p.polish!=1) || (p.device_placement!=0 && p.device_placement!=1))
            throw std::invalid_argument("expected a zero or one flag");
        Options o;
        o.backend=Backend(p.backend);
        o.threads=p.threads;o.sweeps=p.sweeps;
        o.max_cells=p.max_cells;o.max_rounds=p.max_rounds;o.exchanges=p.exchanges;
        o.polish=p.polish!=0;o.device_placement=p.device_placement!=0;
        o.max_ratio=p.max_ratio;o.min_spacing=p.min_spacing;o.quality=p.quality;o.short_ratio=p.short_ratio;
        const auto lengths=copy_in<double>(n,h);
        DelaunayReport r;
        Mesh m=report ? plan->data.adapt_delaunay(lengths,o,r) : plan->data.adapt(lengths,o);
        if(report){
            *report={r.before.interior,r.before.violations,r.before.ties,r.before.exact_tests,
                     r.after.interior,r.after.violations,r.after.ties,r.after.exact_tests,
                     r.flips23,r.flips32,r.passes,r.geometry_rejects,r.shape_rejects,r.size_rejects,
                     r.conflict_rejects,r.cap_rejects};
        }
        const auto& s=m.stats;
        lm_stats stats{int(m.vertices.size()),int(m.cells.size()),plan->data.base_cells(),s.rounds,s.splits,
            s.long_boundary,s.long_interior,int(s.stop),s.refine_threads,s.host_threads,s.moves,s.before_finish,
            s.contractions,s.exchanges,s.placed_on_device,plan->data.midpoint_levels(),s.scanned,s.dense,s.min_quality,s.volume_drift};
        return new lm_mesh{std::move(m),stats};
    });
}
lm_mesh* lm_adapt(const lm_plan* plan,int32_t n,const double* h,const lm_options* options){
    return adapt_impl(plan,n,h,options,nullptr);
}
lm_mesh* lm_adapt_delaunay(const lm_plan* plan,int32_t n,const double* h,
                           const lm_options* options,lm_delaunay_stats* report){
    if(!report){std::snprintf(error,sizeof(error),"null Delaunay report");return nullptr;}
    *report={};
    return adapt_impl(plan,n,h,options,report);
}
const lm_stats* lm_info(const lm_mesh* mesh){return mesh?&mesh->info:nullptr;}
const void* lm_xyzh(const lm_mesh* mesh){return mesh?mesh->data.vertices.data():nullptr;}
const void* lm_tets(const lm_mesh* mesh){return mesh?mesh->data.cells.data():nullptr;}
void lm_free_mesh(lm_mesh* mesh){delete mesh;}
void lm_free_plan(lm_plan* plan){delete plan;}
void lm_free_seed(lm_seed* seed){delete seed;}
}
