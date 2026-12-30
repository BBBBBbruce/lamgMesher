#pragma once
#include <vector>
#include <memory>

namespace lamg {
namespace detail { struct Grid; struct Prepared; }
struct Point { double x, y, z; };
struct Tri { int v[3]; };
struct Tet { int v[4]; };
struct Domain {
    std::vector<Point> boundary;
    std::vector<Tri> triangles;  // oriented out of the solid
    std::vector<Point> seed;
    std::vector<Tet> cells;
};

enum class Backend { cpu, cuda };
struct Options {
    Backend backend = Backend::cpu;
    int threads = 1;         // host team, including the CPU refinement path
    int sweeps = 4;          // zero keeps a strict subdivision of the seed
    double min_spacing = .55; // hard lower bound for new spokes, in local edge units
    int max_cells = 2000000;
    int max_rounds = 64;
    double max_ratio = 1.6;
    double quality = .027;   // normalized determinant floor for optional splits
    int exchanges = 3;      // maximum ring replacement passes
    double short_ratio = .70;
    bool polish = true;
    bool device_placement = false; // CUDA refinement plus host placement by default
};
enum class Stop { satisfied, quality, round_limit, cell_limit };
const char* name(Stop);
struct Stats {
    Stop stop = Stop::satisfied;
    long long scanned=0, dense=0;
    int rounds = 0, splits = 0, long_interior = 0, long_boundary = 0;
    int contractions=0, exchanges=0;
    bool placed_on_device=false;
    int refine_threads = 0, host_threads = 1, moves = 0, before_finish = 0;
    double min_quality = 1, volume_drift = 0;
};
struct Vertex { Point p; double h; };
struct Mesh {
    std::vector<Vertex> vertices; // requested boundary first
    std::vector<Tet> cells;
    Stats stats;
};

// Normalize and check one coarse mesh once. Share it with Plans that
// prescribe different compatible surface subdivisions of the same solid.
class PreparedSeed {
    std::shared_ptr<const detail::Prepared> state_;
    friend class Plan;
public:
    PreparedSeed(const std::vector<Point>& points, const std::vector<Tet>& cells,
                 int max_cells=2000000, int workers=1);
};

struct DelaunayAudit {
    int interior=0, violations=0, ties=0, exact_tests=0;
};
struct DelaunayReport {
    DelaunayAudit before, after;
    int flips23=0, flips32=0, passes=0;
    int geometry_rejects=0, shape_rejects=0, size_rejects=0, conflict_rejects=0;
    int cap_rejects=0;
};

// Geometry and interpolation weights are reusable across sizing fields.
class Plan {
    struct Sample { Tet input; double w[4]; };
    std::vector<Sample> samples_;
    std::vector<Point> points_;
    std::shared_ptr<const detail::Grid> geometry_;
    std::vector<Tet> cells_;
    std::vector<Tri> shell_;
    std::vector<unsigned long long> fixed_;
    int nseed_, nb_, layers_=0;
    long double volume6_;
public:
    explicit Plan(const Domain& domain, int max_cells = 2000000, int workers=1);
    Plan(const PreparedSeed& seed, const std::vector<Point>& boundary,
         const std::vector<Tri>& triangles, int max_cells=2000000);
    Mesh adapt(const std::vector<double>& h, Options options = {}) const;
    // Extra host topology pass on the final positions. A bounded local
    // improvement, with exact ties retained and no change to the boundary.
    Mesh adapt_delaunay(const std::vector<double>& h, Options options,
                        DelaunayReport& report) const;
    int midpoint_levels() const { return layers_; }
    int base_cells() const { return static_cast<int>(cells_.size()); }
};
}
