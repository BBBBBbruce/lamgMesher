#include <lamg_c.h>
#include <lamg_version.h>
#include <stdio.h>

int main(void) {
    const double p[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1, .25,.25,.25};
    const int32_t cells[] = {4,1,2,3, 0,4,2,3, 0,1,4,3, 0,1,2,4};
    const int32_t shell[] = {1,2,3, 0,3,2, 0,1,3, 0,2,1};
    const double h[] = {.28,.28,.28,.28,.24};
    lm_options opt = lm_defaults();
    lm_seed *seed = NULL;
    lm_plan *plan = NULL;
    lm_mesh *mesh = NULL;
    int exit_code = 1;
    if (lm_abi_version() != LAMG_MESHER_C_ABI) return 1;
    seed = lm_prepare(5, p, 4, cells, opt.max_cells);
    if (!seed) goto done;
    plan = lm_bind(seed, 4, p, 4, shell, opt.max_cells);
    if (!plan) goto done;
    mesh = lm_adapt(plan, 5, h, &opt);
    if (!mesh) goto done;
    const lm_stats *s = lm_info(mesh);
    printf("lamgMesher v%s   cells = %d   status = %d\n", LAMG_MESHER_VERSION, (int)s->cells, (int)s->stop);
    exit_code = s->stop >= LM_ROUND_LIMIT ? 2 : 0;
done:
    if (exit_code == 1) fprintf(stderr, "%s\n", lm_error());
    lm_free_mesh(mesh);
    lm_free_plan(plan);
    lm_free_seed(seed);
    return exit_code;
}
