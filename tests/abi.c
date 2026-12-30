/* Link with liblamg, no C++ headers needed. */
#include "lamg_c.h"
#include <stdio.h>
#include <string.h>

#define CHECK(q) do { if (!(q)) { fprintf(stderr,"line %d %s\n",__LINE__,lm_error()); return 1; } } while (0)
int main(void) {
    double x[]={0,0,0, 1,0,0, 0,1,0, 0,0,1, .25,.25,.25};
    int32_t t[]={1,2,3, 0,3,2, 0,1,3, 0,2,1};
    int32_t c[]={4,1,2,3, 0,4,2,3, 0,1,4,3, 0,1,2,4};
    double h[]={.28,.28,.28,.28,.24};
    CHECK(lm_abi_version()==1);
    CHECK(!lm_prepare(5,0,4,c,100) && *lm_error());
    CHECK(!lm_info(0) && !lm_xyzh(0) && !lm_tets(0));
    lm_seed *s=lm_prepare(5,x,4,c,100);
    CHECK(s && !*lm_error());
    lm_plan *p=lm_bind(s,4,x,4,t,100);
    CHECK(p);
    lm_free_seed(s);
    CHECK(!lm_adapt(p,4,h,0) && *lm_error());
    lm_options o=lm_defaults();
    o.backend=-1;
    CHECK(!lm_adapt(p,5,h,&o) && *lm_error());
    o.backend=LM_CPU;
    o.polish=-1;
    CHECK(!lm_adapt(p,5,h,&o) && *lm_error());
    o.polish=1;
    o.max_rounds=0;
    lm_mesh *m=lm_adapt(p,5,h,&o);
    CHECK(m && lm_info(m)->stop==LM_ROUND_LIMIT);
    CHECK(lm_info(m)->cells==4 && !memcmp(lm_tets(m),c,sizeof(c)));
    lm_free_mesh(m);
    lm_delaunay_stats report;
    CHECK(!lm_adapt_delaunay(p,5,h,&o,0) && *lm_error());
    m=lm_adapt_delaunay(p,5,h,&o,&report);
    CHECK(m && lm_info(m)->stop==LM_ROUND_LIMIT && report.before_interior==6);
    CHECK(report.before_violations==report.after_violations && !report.flips23 && !report.flips32);
    CHECK(lm_info(m)->cells==4 && !memcmp(lm_tets(m),c,sizeof(c)));
    lm_free_mesh(m);
    m=lm_adapt(p,5,h,0);
    lm_free_plan(p);
    CHECK(m && lm_info(m)->base==4 && lm_info(m)->cells>4);
    CHECK(lm_info(m)->long_boundary==6 && lm_info(m)->scanned<=lm_info(m)->dense);
    double first[4];
    memcpy(first,lm_xyzh(m),sizeof(first));
    CHECK(first[0]==0 && first[1]==0 && first[2]==0 && first[3]==h[0]);
    lm_free_mesh(m);
    lm_free_mesh(0);
    puts("C ABI ownership, errors, statistics and buffers passed");
    return 0;
}
