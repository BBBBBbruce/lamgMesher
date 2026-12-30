#include "../lamg.hpp"
#include "../lamg_version.h"
#include <charconv>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace lamg;
int read_count(std::istream& in) {
    int k;
    if (!(in >> k) || k <= 0 || k > 50000000) throw std::invalid_argument("invalid count");
    return k;
}
int parse(const std::string& s) {
    int n;
    auto a = std::from_chars(s.data(),s.data()+s.size(),n);
    if (a.ec != std::errc{} || a.ptr != s.data()+s.size() || n < 0)
        throw std::invalid_argument("invalid integer");
    return n;
}
// Text output on large meshes is dominated by millions of tiny stream
// operations. Convert a row into a bounded chunk, then submit one write.
class MeshText {
    char data[65536];
    size_t used=0;
public:
    void flush(){
        if(used)std::cout.write(data,static_cast<std::streamsize>(used));
        used=0;
        if(!std::cout)throw std::runtime_error("failed to write mesh");
    }
    void put(double value) {
        auto r=std::to_chars(data+used,data+sizeof(data),value,std::chars_format::general,17);
        if(r.ec!=std::errc{})throw std::runtime_error("failed to format vertex");
        used=size_t(r.ptr-data);
    }
    void put(int value){
        auto r=std::to_chars(data+used,data+sizeof(data),value);
        if(r.ec!=std::errc{})throw std::runtime_error("failed to format index");
        used=size_t(r.ptr-data);
    }
    template<class... Values> void row(Values... args){
        // At most five values. A signed binary64 with 17 significant
        // digits, a decimal point and exponent fits in 25 characters.
        static_assert(sizeof...(args)<=5);
        if(sizeof(data)-used<160)flush();
        ((put(args),data[used++]=' '),...);
        data[used-1]='\n';
    }
};
void write(const Domain& d, const Mesh& m) {
    MeshText text;
    std::cout << "MeshVersionFormatted 2\nDimension 3\nVertices\n" << m.vertices.size() << '\n';
    for (auto a:m.vertices)text.row(a.p.x,a.p.y,a.p.z,0);
    text.flush();
    std::cout << "Triangles\n" << d.triangles.size() << '\n';
    for (auto t:d.triangles)text.row(t.v[0]+1,t.v[1]+1,t.v[2]+1,1);
    text.flush();
    std::cout << "Tetrahedra\n" << m.cells.size() << '\n';
    for (auto t:m.cells)text.row(t.v[0]+1,t.v[1]+1,t.v[2]+1,t.v[3]+1,1);
    text.flush();
    std::cout << "End\n" << std::flush;
    if(!std::cout)throw std::runtime_error("failed to write mesh");
}
}
int main(int argc, char** argv) try {
    std::ios::sync_with_stdio(false);
    if (argc == 2) {
        const std::string flag(argv[1]);
        if (flag == "--version") {
            std::cout << "lamgMesher v" LAMG_MESHER_VERSION "\n";
            return 0;
        }
        if (flag == "--help" || flag == "-h") {
            std::cout <<
                "lamgMesher v" LAMG_MESHER_VERSION "  |  Static tetrahedral mesh adaptation\n"
                "Usage: lamg-mesh MODE INPUT.lmg [MAX_CELLS [MAX_ROUNDS [HOST_THREADS]]] [--delaunay] > OUTPUT.mesh\n"
                "       lamg-mesh --version | --features | --help\n\n"
                "Modes: cpu, cuda (GPU refinement), cuda-place (GPU refinement and placement).\n"
                "Option: --delaunay checks the empty-sphere condition and tries guarded local flips on the host.\n"
                "Input: compatible triangular shell, volume seed and target edge lengths in LMG1 format.\n"
                "Defaults: 2000000 cells, 64 rounds and at most 12 OpenMP workers.\n"
                "Mesh output is Medit ASCII on stdout. Statistics are JSON on stderr.\n"
                "Exit 0: complete or guard_limited (check residual long edges).\n"
                "Exit 1: invalid request or execution error. Exit 2: budget limit with partial output.\n";
            return 0;
        }
        if (flag == "--features") {
            std::cout << "{\"version\":\"" LAMG_MESHER_VERSION "\",\"abi\":" << LAMG_MESHER_C_ABI
                      << ",\"openmp\":"
#ifdef _OPENMP
                      << "true"
#else
                      << "false"
#endif
                      << ",\"cuda_built\":"
#ifdef LAMG_CUDA
                      << "true"
#else
                      << "false"
#endif
                      << "}\n";
            return 0;
        }
    }
    const bool optimize = argc >= 4 && std::string(argv[argc-1]) == "--delaunay";
    if (optimize) --argc;
    if (argc < 3 || argc > 6) throw std::invalid_argument(
        "usage: lamg-mesh cpu|cuda|cuda-place input.lmg [max_cells [max_rounds [host_threads]]] [--delaunay] > out.mesh");
    std::string mode = argv[1];
    Options opt;
#ifdef _OPENMP
    opt.threads = std::min(12,omp_get_max_threads());
#endif
    if (mode == "cuda" || mode == "cuda-place") {
        opt.backend = Backend::cuda;
        opt.device_placement = mode == "cuda-place";
    }
    else if (mode != "cpu") throw std::invalid_argument("expected cpu, cuda or cuda-place");
    if (argc >= 4) opt.max_cells = parse(argv[3]);
    if (argc >= 5) opt.max_rounds = parse(argv[4]);
    if (argc == 6) opt.threads = parse(argv[5]);
    std::ifstream in(argv[2]);
    std::string magic;
    if (!(in >> magic) || magic != "LMG1") throw std::invalid_argument("expected LMG1 input");
    Domain d;
    int nb = read_count(in), nt = read_count(in), np = read_count(in), nc = read_count(in);
    if (opt.max_cells>50000000 || nc>opt.max_cells)
        throw std::invalid_argument("invalid cell budget");
    if (np>4*nc || nt>4*opt.max_cells || nb>3*nt)
        throw std::invalid_argument("input counts exceed available incidence slots");
    d.boundary.resize(nb);
    d.triangles.resize(nt);
    d.seed.resize(np);
    d.cells.resize(nc);
    std::vector<double> h(np);
    for (auto& p : d.boundary) in >> p.x >> p.y >> p.z;
    for (auto& t : d.triangles) for (auto& i : t.v) in >> i;
    for (int i = 0; i < np; ++i) {
        auto& p = d.seed[i];
        in >> p.x >> p.y >> p.z >> h[i];
    }
    for (auto& t : d.cells) for (auto& i : t.v) in >> i;
    if (!in || (in >> magic)) throw std::invalid_argument("incomplete or extra request data");
    Plan plan(d,opt.max_cells,opt.threads);
    DelaunayReport report;
    Mesh m = optimize ? plan.adapt_delaunay(h,opt,report) : plan.adapt(h,opt);
    write(d,m);
    const auto& s = m.stats;
    std::cerr << std::setprecision(17) << "{\"backend\":\"" << mode
              << "\",\"base_cells\":" << plan.base_cells() << ",\"midpoint_levels\":" << plan.midpoint_levels() << ",\"cells\":" << m.cells.size()
              << ",\"nodes\":" << m.vertices.size() << ",\"rounds\":" << s.rounds
              << ",\"splits\":" << s.splits << ",\"stop\":\"" << name(s.stop)
              << "\",\"long_boundary\":" << s.long_boundary << ",\"long_interior\":" << s.long_interior
              << ",\"refine_threads\":" << s.refine_threads << ",\"host_threads\":" << s.host_threads
              << ",\"moves\":" << s.moves << ",\"long_before_moves\":" << s.before_finish
              << ",\"scanned\":" << s.scanned << ",\"dense\":" << s.dense
              << ",\"contractions\":" << s.contractions << ",\"exchanges\":" << s.exchanges
              << ",\"placed_on_device\":" << (s.placed_on_device ? "true" : "false")
              << ",\"min_quality\":" << s.min_quality << ",\"volume_drift\":" << s.volume_drift;
    if (optimize) {
        const auto& r=report;
        std::cerr << ",\"delaunay\":{\"before_interior\":" << r.before.interior
                  << ",\"before_violations\":" << r.before.violations << ",\"before_ties\":" << r.before.ties
                  << ",\"before_exact_tests\":" << r.before.exact_tests
                  << ",\"after_interior\":" << r.after.interior << ",\"after_violations\":" << r.after.violations
                  << ",\"after_ties\":" << r.after.ties << ",\"after_exact_tests\":" << r.after.exact_tests
                  << ",\"flips23\":" << r.flips23 << ",\"flips32\":" << r.flips32 << ",\"passes\":" << r.passes
                  << ",\"geometry_rejects\":" << r.geometry_rejects << ",\"shape_rejects\":" << r.shape_rejects
                  << ",\"size_rejects\":" << r.size_rejects << ",\"conflict_rejects\":" << r.conflict_rejects
                  << ",\"cap_rejects\":" << r.cap_rejects << "}";
    }
    std::cerr << "}\n";
    return (s.stop == Stop::cell_limit || s.stop == Stop::round_limit) ? 2 : 0;
} catch (const std::exception& e) {
    std::cerr << "lamg-mesh: " << e.what() << '\n';
    return 1;
}
