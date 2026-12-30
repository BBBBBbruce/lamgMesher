#ifndef LAMG_C_H
#define LAMG_C_H
/* Optional C interface to the same C++ mesher. Input arrays are copied.
 * Coordinates are doubles, indices are zero-based signed 32-bit integers.
 * A null result signals failure. Inspect lm_error() before the next call.
 * Destroy the mesh, plan and seed independently when done with each. */
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct lm_seed lm_seed;
typedef struct lm_plan lm_plan;
typedef struct lm_mesh lm_mesh;
enum lm_backend { LM_CPU=0, LM_CUDA=1 };
enum lm_stop { LM_SATISFIED=0, LM_GUARD=1, LM_ROUND_LIMIT=2, LM_CELL_LIMIT=3 };

typedef struct lm_options {
    int32_t backend, threads, sweeps, max_cells, max_rounds, exchanges;
    int32_t polish, device_placement; /* 0 or 1 */
    double max_ratio, min_spacing, quality, short_ratio;
} lm_options;

typedef struct lm_stats {
    int32_t vertices, cells, base, rounds, splits, long_boundary, long_interior, stop;
    int32_t refine_threads, host_threads, moves, before_finish, contractions, exchanges, placed_on_device, midpoint_levels;
    int64_t scanned, dense;
    double min_quality, volume_drift;
} lm_stats;

int32_t lm_abi_version(void);
int32_t lm_has_cuda(void);
const char* lm_error(void);
lm_options lm_defaults(void);
lm_seed* lm_prepare(int32_t n, const double* xyz, int32_t nc, const int32_t* cells, int32_t limit);
/* Optional parallel preparation. lm_prepare remains the serial entry point. */
lm_seed* lm_prepare_threads(int32_t n, const double* xyz, int32_t nc, const int32_t* cells,
                            int32_t limit, int32_t workers);
lm_plan* lm_bind(const lm_seed* seed, int32_t nb, const double* boundary,
                 int32_t nt, const int32_t* triangles, int32_t limit);
lm_mesh* lm_adapt(const lm_plan* plan, int32_t n, const double* lengths, const lm_options* options);
/* Optional host-side topology improvement. The caller provides a writable
 * report. The regular lm_adapt entry and existing layouts are unchanged. */
typedef struct lm_delaunay_stats {
    int32_t before_interior, before_violations, before_ties, before_exact_tests;
    int32_t after_interior, after_violations, after_ties, after_exact_tests;
    int32_t flips23, flips32, passes;
    int32_t geometry_rejects, shape_rejects, size_rejects, conflict_rejects, cap_rejects;
} lm_delaunay_stats;
lm_mesh* lm_adapt_delaunay(const lm_plan* plan, int32_t n, const double* lengths,
                           const lm_options* options, lm_delaunay_stats* report);
const lm_stats* lm_info(const lm_mesh* mesh);
/* Read-only buffers valid until lm_free_mesh. Four doubles (x,y,z,h)
 * per vertex, four int32_t indices per tetrahedron. */
const void* lm_xyzh(const lm_mesh* mesh);
const void* lm_tets(const lm_mesh* mesh);
void lm_free_mesh(lm_mesh* mesh);
void lm_free_plan(lm_plan* plan);
void lm_free_seed(lm_seed* seed);
#ifdef __cplusplus
}
#endif
#endif
