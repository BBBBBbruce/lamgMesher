#include <lamg.hpp>
#include <lamg_version.h>
#include <iostream>

int main() {
    lamg::Domain d;
    d.boundary = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    d.triangles = {{{1,2,3}},{{0,3,2}},{{0,1,3}},{{0,2,1}}};
    d.seed = d.boundary;
    d.seed.push_back({0.25,0.25,0.25});
    d.cells = {{{4,1,2,3}},{{0,4,2,3}},{{0,1,4,3}},{{0,1,2,4}}};
    const lamg::Plan plan(d);
    for (double length : {0.35, 0.28}) {
        std::vector<double> h(d.seed.size(), length);
        h.back() = 0.24;
        lamg::Mesh m = plan.adapt(h);
        std::cout << "lamgMesher v" LAMG_MESHER_VERSION "   h = " << length
                  << "   cells = " << m.cells.size() << "   " << lamg::name(m.stats.stop) << '\n';
        if (m.cells.empty() || m.stats.stop == lamg::Stop::round_limit ||
            m.stats.stop == lamg::Stop::cell_limit) return 1;
    }
}
