#include "lamg.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

namespace {
using namespace lamg;
#define check(ok) do { if (!(ok)) throw std::runtime_error(std::string("failed at ")+std::to_string(__LINE__)+" "+#ok); } while(0)
template<class F> void rejected(F test) {
    try { test(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("accepted invalid request");
}
Domain sample() {
    Domain d;
    d.boundary = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    d.triangles = {{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    d.seed = d.boundary;
    d.seed.push_back({.25,.25,.25});
    d.cells = {{4,1,2,3},{0,4,2,3},{0,1,4,3},{0,1,2,4}};
    return d;
}
void identical(const Mesh& a, const Mesh& b) {
    check(a.vertices.size()==b.vertices.size() && a.cells.size()==b.cells.size());
    for (size_t i=0; i<a.vertices.size(); ++i) {
        auto x = a.vertices[i], y = b.vertices[i];
        check(x.p.x==y.p.x && x.p.y==y.p.y && x.p.z==y.p.z && x.h==y.h);
    }
    for (size_t i=0; i<a.cells.size(); ++i)
        for (int j=0; j<4; ++j) check(a.cells[i].v[j]==b.cells[i].v[j]);
    auto u=a.stats, v=b.stats;
    check(u.stop==v.stop && u.rounds==v.rounds && u.splits==v.splits &&
          u.long_interior==v.long_interior && u.long_boundary==v.long_boundary &&
          u.contractions==v.contractions && u.exchanges==v.exchanges &&
          u.scanned==v.scanned && u.dense==v.dense &&
          u.moves==v.moves && u.before_finish==v.before_finish && u.min_quality==v.min_quality && u.volume_drift==v.volume_drift);
}
Mesh run(const Plan& p, const std::vector<double>& h, Options o) {
    Mesh a = p.adapt(h,o);
    check(a.stats.host_threads == o.threads);
    check(a.stats.refine_threads == (o.backend==Backend::cpu ? o.threads : 0));
    if (o.backend==Backend::cuda) {
        check(!a.stats.placed_on_device);
        o.device_placement=true;
        auto b=p.adapt(h,o);
        identical(a,b);
        if(o.sweeps && a.stats.moves)check(b.stats.placed_on_device);
    }
    o.threads = 1;
    o.backend = Backend::cpu;
    identical(a,p.adapt(h,o));
    return a;
}

void many_components(Options opt) {
    // Exercise full and partial GPU blocks, including updates owned by a
    // different block. Interleave the four incident cells of each component.
    Domain d;
    std::vector<double> h;
    auto part = sample();
    constexpr int parts = 313;
    for (int k = 0; k < parts; ++k) {
        for (Point p : part.boundary) {
            p.x += 2*k;
            d.boundary.push_back(p);
        }
        for (Tri t : part.triangles) {
            for (int& v : t.v) v += 4*k;
            d.triangles.push_back(t);
        }
        for (Point p : part.seed) {
            p.x += 2*k;
            d.seed.push_back(p);
            h.push_back(.22 + .1*p.y + .03*(k%5));
        }
    }
    for (auto cell : part.cells) for (int k = 0; k < parts; ++k) {
        Tet t = cell;
        for (int& v : t.v) v += 5*k;
        d.cells.push_back(t);
    }
    auto m = run(Plan(d),h,opt);
    check(m.stats.splits >= parts && m.stats.rounds > 1);
    // An affine size function on each component must survive subdivision.
    for (auto a : m.vertices) {
        int k = int(a.p.x/2);
        check(std::abs(a.h-(.22+.1*a.p.y+.03*(k%5))) < 1e-14);
    }
    std::set<std::pair<int,int>> edges, fixed;
    for (auto t : d.triangles) for (int i : t.v) for (int j : t.v)
        if (i < j) fixed.emplace(i,j);
    for (auto t : m.cells) for (int i : t.v) for (int j : t.v)
        if (i < j) edges.emplace(i,j);
    int inside = 0, surface = 0;
    for (auto e : edges) {
        auto a = m.vertices[e.first], b = m.vertices[e.second];
        double l = std::hypot(a.p.x-b.p.x,a.p.y-b.p.y,a.p.z-b.p.z);
        if (l > opt.max_ratio*(a.h+b.h)/2) (fixed.count(e) ? surface : inside)++;
    }
    check(inside == m.stats.long_interior && surface == m.stats.long_boundary);
}
}
int main(int argc, char** argv) try {
    Options o;
    if (argc > 1 && std::string(argv[1])=="cuda") o.backend=Backend::cuda;
    if (argc>2) o.threads=std::stoi(argv[2]);
    auto d = sample();
    Plan p(d);
    std::vector<double> h(5,.29);
    auto a = run(p,h,o);
    PreparedSeed shared(d.seed,d.cells);
    identical(a,run(Plan(shared,d.boundary,d.triangles),h,o));
    check(a.stats.rounds>0 && a.stats.splits>0 && a.stats.long_boundary==6);
    auto coarse = run(p,std::vector<double>(5,2.),o);
    check(coarse.stats.stop==Stop::satisfied && coarse.stats.long_boundary==0 && coarse.cells.size()==4);
    identical(a,run(p,h,o));
    Options cap = o;
    cap.max_cells = 5;
    auto blocked = run(p,h,cap);
    check(blocked.stats.stop==Stop::cell_limit && blocked.stats.splits==0 && blocked.cells.size()==4);
    cap = o;
    cap.max_rounds = 0;
    check(run(p,h,cap).stats.stop==Stop::round_limit);
    cap = o;
    cap.quality = .9;
    check(run(p,h,cap).stats.stop==Stop::quality);
    // Shared seed edge split twice, with the child listed before its parent.
    d.boundary.push_back({.25,0,0});
    d.boundary.push_back({.5,0,0});
    d.triangles={{1,2,3},{0,3,2},{0,4,3},{4,5,3},{5,1,3},{0,2,4},{4,2,5},{5,2,1}};
    Plan q(d);
    auto b = run(q,{1,3,2,2,2},o);
    Plan cached(shared,d.boundary,d.triangles);
    identical(b,run(cached,{1,3,2,2,2},o));
    identical(run(q,h,o),run(cached,h,o));
    check(b.vertices[4].h==1.5 && b.vertices[5].h==2 && b.stats.volume_drift<1e-14);
    check(b.cells.size()>4);
    rejected([&]{ Plan bad(d,4); });
    // Split one surface triangle at an interior point.
    d=sample();
    d.boundary.push_back({.25,.25,0});
    d.triangles.pop_back();
    d.triangles.insert(d.triangles.end(),{{0,2,4},{2,1,4},{1,0,4}});
    check(run(Plan(d),{1,3,5,1,1},o).vertices[4].h==2.5);
    d.boundary[4].z=.01;
    rejected([&]{ Plan bad(d); });
    d=sample();
    std::swap(d.cells[0].v[0],d.cells[0].v[1]);
    identical(a,run(Plan(d),h,o));
    rejected([&]{ p.adapt({1.},o); });
    rejected([&]{ p.adapt({1.,0.,1.,1.,1.},o); });
    rejected([&]{ p.adapt({1.,1.,1.,1.,std::numeric_limits<double>::quiet_NaN()},o); });
    d=sample(); d.cells.push_back(d.cells[0]); rejected([&]{ Plan bad(d); });
    d=sample(); d.cells[0].v[0]=12; rejected([&]{ Plan bad(d); });
    d=sample(); d.seed[4].z=0; rejected([&]{ Plan bad(d); });
    d=sample(); d.triangles.pop_back(); rejected([&]{ Plan bad(d); });
    d=sample(); d.boundary[1].x=1.01; rejected([&]{ Plan bad(d); });
    d=sample(); d.triangles[0].v[1]=3; rejected([&]{ Plan bad(d); });
    d=sample(); for (auto& t:d.triangles) std::swap(t.v[0],t.v[1]);
    rejected([&]{ Plan bad(d); });
    rejected([&]{ Options invalid=o; invalid.threads=0; p.adapt(h,invalid); });
    rejected([&]{ Options invalid=o; invalid.min_spacing=-1; p.adapt(h,invalid); });
    rejected([&]{ Options invalid=o; invalid.sweeps=-1; p.adapt(h,invalid); });
    rejected([&]{ Options v=o; v.backend=Backend(2); p.adapt(h,v); });
    rejected([&]{ Options v=o; v.short_ratio=1.1; p.adapt(h,v); });
    rejected([&]{ Options v=o; v.exchanges=9; p.adapt(h,v); });
    rejected([&]{ Options v=o; v.max_rounds=-1; p.adapt(h,v); });
    rejected([&]{ Options v=o; v.quality=std::numeric_limits<double>::quiet_NaN(); p.adapt(h,v); });
    d=sample(); d.boundary[2].y=std::numeric_limits<double>::infinity(); rejected([&]{ Plan bad(d); });
    d=sample(); d.seed[4]=d.seed[0]; rejected([&]{ Plan bad(d); });
    d=sample(); d.boundary[2]=d.boundary[0]; rejected([&]{ Plan bad(d); });
    // Two solids meeting only at one vertex give two cycles in that vertex link.
    Domain pinch;
    pinch.seed=pinch.boundary={{0,0,0},{1,0,0},{0,1,0},{0,0,1},{-1,0,0},{0,-1,0},{0,0,-1}};
    pinch.cells={{0,1,2,3},{0,5,4,6}};
    pinch.triangles={{1,2,3},{0,3,2},{0,1,3},{0,2,1},{5,4,6},{0,6,4},{0,5,6},{0,4,5}};
    rejected([&]{ Plan bad(pinch); });
    many_components(o);
    std::cout << "geometry, plan reuse, field, limits, rejection and backend parity passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
