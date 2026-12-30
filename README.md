# lamgMesher v0.5.3

[Download v0.5.3](https://github.com/BBBBBbruce/lamgMesher/releases/tag/v0.5.3) · [Build and run](#build-and-run) · [Comparison](#comparison-with-gmsh-and-ftetwild) · [Inputs](#input-contract) · [Status codes](#interpreting-the-result) · [Changes](CHANGELOG.md) · [License](LICENSE)

**Adaptive tetrahedral meshing in C++17, with optional CUDA acceleration.** Supply a coarse tetrahedral mesh and a target edge length at each vertex. lamgMesher adapts the interior while preserving the prescribed surface triangles.

![Cutaway meshes of a spur gear, a flanged elbow and an impeller, with gold surface triangles and blue interior faces](docs/tetrahedra.png)

*Spur gear, flanged elbow and impeller. Removing whole tetrahedra exposes the interior faces in blue. The prescribed surface is gold.*

**From STL to a tetrahedral mesh.** For these three parts, we used Gmsh to fill each closed STL with a coarse tetrahedral mesh. We then assigned target edge lengths and ran lamgMesher with `--delaunay`. The v0.5.3 command line reads an [`LMG1` request](#plain-text-command-line) and writes a Medit `.mesh` file. If you already have a coarse mesh, you can skip the STL preparation step.

lamgMesher grew out of Zhiyuan Zhang’s work in [Kartic Subr’s Timely Approximations Group](https://homepages.inf.ed.ac.uk/ksubr/) at the University of Edinburgh. Our paper [*Learned Adaptive Mesh Generation*](https://arxiv.org/abs/2505.20457) describes how to predict a sizing field from a coarse Poisson solution. You can use lamgMesher with a learned or hand-designed field.

**Company contact** · [liftai2024@gmail.com](mailto:liftai2024@gmail.com).

## Comparison with Gmsh and fTetWild

### A closer look at sizing

On this curved phone stand, lamgMesher followed the requested edge lengths more closely and used more tetrahedra. Green marks cells close to the target. Orange and red mark cells with longer edges.

![Sections through the same phone stand. Median volume sizing errors on Part 16 were 15.0% for lamgMesher, 74.1% for Gmsh 5.0.0 and 129.2% for fTetWild.](docs/sizing-section.png)

We selected [Part 16](INITIAL.md#part-16-mesh-sections) to illustrate a large difference in sizing. The percentages measure error throughout the volume at the **8,142 locations covered by all three meshes**. The gap to fTetWild was smaller across the full comparison below.

### Results across parts

We tested the same requested edge lengths on **50 production parts**. lamgMesher and Gmsh passed geometry checks on all 50. fTetWild timed out on 10 parts and missed the relaxed geometry tolerances on six more. The chart uses the **same 34 parts** for all three tools.

![Median sizing errors, first-percentile dihedral angles and elapsed times for lamgMesher, Gmsh 5.0.0 and fTetWild on 34 parts.](docs/comparison.png)

On these 34 parts, median volume sizing error was **13.23%** for lamgMesher, **14.95%** for fTetWild and **97.24%** for Gmsh. We measured edge lengths inside the volume against the requested field at up to 8,192 sample points per part. fTetWild produced better angles at the low end of the distribution, but changed the surface triangulation. Its sizing errors use only the locations covered by its output.

**Timing.** lamgMesher reused the seed with 12 CPU threads and local Delaunay flips off. Gmsh filled the volume from the surface with 8 threads. Both used warm in-memory calls. The fTetWild command used up to 8 threads and included startup and file I/O.

[Plot data (CSV)](docs/comparison.csv) · [50-part summary, sizing metrics and CPU/CUDA timings](INITIAL.md)

## Build and run

The C++ core runs without Gmsh, fTetWild, a FEM framework or Python. Use CMake 3.20 or newer, a C++17 compiler and OpenMP. The C interface test also needs a C compiler. For serial execution set `-DLAMG_OPENMP=OFF`. All backends use double precision. Avoid fast-math and reassociation when checking agreement.

### First run

Start with the CPU and use up to one worker per physical core. The bundled example refines the larger bearing eye of a connecting link. Run these commands from the top of the source tree.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
build/lamg-mesh --version
build/lamg-mesh --features
build/lamg-mesh cpu examples/link.lmg 2000000 64 4 --delaunay > link.mesh
python3 -B examples/section.py link.mesh section.svg   # optional, standard library only
```

The mesh is Medit ASCII. Inspect the JSON on standard error, especially `stop`, `long_boundary`, and `long_interior`. A useful output can retain long edges. See [the input reader](examples/link.py) and [the two-field example](examples/quickstart.py). Neither requires access to any production asset.

For existing LAMG requests, the [Python adapter](lamg_mesh.py) takes NumPy arrays.

```sh
python3 tests/binding.py build/liblamg.so 12
python3 examples/quickstart.py build/liblamg.so --threads 4
```

### Local Delaunay improvement

Omit the trailing `--delaunay` for the fast path. With it, the host checks each interior face once after vertex placement, then tries bounded 2-to-3 and 3-to-2 flips. The [in-sphere test](src/insphere.hpp) falls back to integer arithmetic on the original binary64 coordinates for near ties. The [flips](src/delaunay.cpp) preserve all vertex positions and prescribed triangles. Each accepted change reduces the number of strict violations, including affected faces outside the cavity. New edges must pass the spacing checks. Shape, volume, connectivity and cell budget limits can prevent a flip.

The JSON `delaunay` record gives the interior face count, strict violations and co-spherical ties before and after the pass. For example, on the bundled link the strict violation count falls from 6,699 of 51,856 faces (12.92%) to 4,833 of 55,248 faces (8.75%). Exact ties count as locally legal. The share is a local diagnostic. The algorithm can leave violations and offers no global constrained Delaunay guarantee. The extra pass takes time and can increase the tetrahedron count. Partial results and strict subdivisions (`sweeps=0`) receive only the audit.

Use `plan.adapt(h, delaunay=True)` in Python and inspect `stats["delaunay"]`. In C++ pass a `lamg::DelaunayReport` by reference to `plan.adapt_delaunay(h, opts, report)`. In C pass a writable `lm_delaunay_stats*` as the final argument to `lm_adapt_delaunay`. All three backends share this host step.

### CPU and CUDA backends

`cpu` uses the host throughout. `cuda` refines on the device and performs placement on the host. `cuda-place` also moves free vertices on the device. In all three modes the host prepares geometry, performs topological cleanup and checks the result. Select the mode explicitly. A CUDA request fails visibly when CUDA is unavailable.

For a Turing device such as the test RTX 2070 SUPER, use compute capability 7.5. Set the architecture to match the target. The CUDA tests require a compatible device and driver. The CPU tests also run in the dual build.

```bash
cmake -S . -B dual -DCMAKE_BUILD_TYPE=Release -DLAMG_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=75
cmake --build dual --parallel 6
ctest --test-dir dual --output-on-failure
dual/lamg-mesh cuda examples/seed.lmg 2000000 64 12 > hybrid.mesh
dual/lamg-mesh cuda-place examples/seed.lmg 2000000 64 12 > device.mesh
python3 tests/binding.py dual/liblamg.so 12 cuda
```

The example above targets the RTX 2070 SUPER. For an RTX 5090 use `-DCMAKE_CUDA_ARCHITECTURES=120` with a toolchain that supports this architecture.

### Minimal build and integration

For a minimal CPU library set `LAMG_OPENMP=OFF`, `LAMG_C_API=OFF` and `LAMG_TESTS=OFF`. A plain C++ build also works.

```bash
c++ -O3 -std=c++17 -ffp-contract=off src/plan.cpp src/cpu.cpp src/improve.cpp src/delaunay.cpp src/main.cpp -o lamg-mesh
./lamg-mesh cpu examples/seed.lmg 2000000 64 1 > serial.mesh
```

For integration with an existing CMake project, use `add_subdirectory` and link to `lamg_core` in C++ or `lamg` in C. The optional `cmake --install build --prefix /your/prefix` installs binaries, headers and the example. The [C header](lamg_c.h) defines the byte layout of the arguments, ownership, and error reporting. The C API is at ABI version 1.

### Install and link

Install into a new prefix. The installed package exports `lamgMesher::core` (static C++), `lamgMesher::c` (shared C ABI when enabled) and `lamgMesher::cli`. Link only the component you need. The C++ component of a CUDA build requires the CUDA toolkit for linking.

```sh
prefix="$PWD/build/install"
cmake --install build --prefix "$prefix"
cmake -S examples/client -B build/client -DCMAKE_PREFIX_PATH="$prefix"
cmake --build build/client
ctest --test-dir build/client --output-on-failure
cmake -S examples/c-client -B build/c-client -DCMAKE_PREFIX_PATH="$prefix"
cmake --build build/c-client
ctest --test-dir build/c-client --output-on-failure
```

The [C++ example](examples/client/main.cpp) reuses a plan. The [C example](examples/c-client/main.c) illustrates allocation, error reporting and releasing resources. The package [version header](lamg_version.h) and `lamg_mesh.__version__` give the release number. The C ABI number is independent.

## Input contract

Supply one existing valid conforming tetrahedral mesh of the domain. This is the mesh on which a coarse FEM solution and the requested sizes may already be available. The input arrays have zero-based indices.

| Array | Shape | Content |
|---|---|---|
| `p` | N × 3 | Distinct finite seed coordinates |
| `c` | T × 4 | Tetrahedra indexing `p`. Negative winding is normalized |
| `h` | N | Positive target edge lengths, in the same physical units as `p` |
| `b` | M × 3 | Exact boundary coordinates in the desired output order |
| `t` | F × 3 | Closed outward triangles indexing `b`, including the correct cavity orientation |

Every seed boundary vertex must occur in `b` with the same coordinates. Each original surface edge must remain intact or be subdivided through a chain of binary midpoints. Additional points inside a seed boundary face are supported if its oriented patch is complete and lies in that face. The output preserves the specified triangulation. It retains `b` as the first M vertices. Free vertices can move or be removed. Do not carry application indices through those edits.

The caller provides a non-self-intersecting domain and conforming seed. Local incidence, orientation, shell and volume checks cannot rule out every possible global self-intersection. Starting from an arbitrary triangle soup, repairing CAD, changing the triangulation across a seed edge, transient coarsening and transferring FEM values are outside this interface. Translate large offsets and rescale extreme coordinates and lengths together before use. The library uses floating-point predicates and a bounded spatial index.

## Two ways to call it

Use the project NPZ format directly with NumPy. The library path is explicit. Choose a new output path.

```bash
python3 examples/link.py request.npz
python3 lamg_mesh.py request.npz output.npz --library build/liblamg.so --threads 12
python3 lamg_mesh.py request.npz gpu.npz --library dual/liblamg.so --threads 12 --backend cuda
```

The output holds `x` (coordinates), `c` (tetrahedra), `t` (the requested triangles), and `stats` (a JSON string). The in-memory call returns fresh arrays, and the input can be released. A plan holds the seed information that it needs, so separate fields can be adapted after closing the original seed handle.

```python
import numpy as np
from lamg_mesh import Library

lib = Library("build/liblamg.so")
with np.load("request.npz", allow_pickle=False) as data:
    b, t, p, c, h = (data[k] for k in "btpch")

x, cells, info = lib.generate(b, t, p, c, h, threads=12)
print(info["stop"], info["long_interior"], info["long_boundary"])

# New surface on the same coarse volume? Call seed.bind(new_b, new_t).
with lib.prepare(p, c, threads=12) as seed:
    plan = seed.bind(b, t)
with plan:
    x1, c1, first = plan.adapt(1.25 * h, threads=12)
    x2, c2, second = plan.adapt(h, threads=12)
```

The C++ equivalent uses the public [header](lamg.hpp). `PreparedSeed` owns normalized geometry, face ownership and the grid for point location. `Plan` adds the prescribed surface, the mandatory volume subdivision and interpolation weights. Both objects are immutable during adaptation. Every adaptation starts from that plan. All scratch data belong to the call.

```cpp
#include "lamg.hpp"

lamg::Mesh generate(const lamg::Domain& d, const std::vector<double>& h) {
    lamg::Options opts;
    opts.threads = 12;
    lamg::PreparedSeed seed(d.seed, d.cells, opts.max_cells, opts.threads);
    lamg::Plan plan(seed, d.boundary, d.triangles, opts.max_cells);
    return plan.adapt(h, opts);
}
```

The library defaults to one worker for safe embedding and serial builds. With OpenMP the native command line defaults to at most 12 workers and honors a smaller OpenMP maximum. Explicit requests may use 1 through 128 workers. Set `OMP_DYNAMIC=FALSE` to discourage runtime resizing. `refine_threads` records the largest host team in CPU refinement, or zero for CUDA. `host_threads` gives the actual final validation team. Some small loops deliberately use fewer workers.

### Plain-text command line

```text
lamg-mesh cpu|cuda|cuda-place request.lmg [max_cells [max_rounds [host_threads]]] [--delaunay]
```

See [seed.lmg](examples/seed.lmg). The first line is `LMG1 M F N T`. Next come M rows of boundary xyz, F rows of triangle indices, N rows of seed xyz and h, and T rows of tetrahedron indices. The output on standard output uses Medit ASCII with **one-based** connectivity. Boundary and cell labels are set to 1. Statistics go to standard error as JSON on a completed call. The plain-text tool includes parsing and formatting costs. Timings of the in-memory API exclude them.

## Interpreting the result

A geometric pass and an accurate size field are different properties. Each non-surface edge is compared with h at its midpoint. A prescribed surface may already have edges much longer than h. An edge touching the surface but absent from `t` is a volume edge. `long_boundary` and `long_interior` count the two disjoint groups over the threshold. The threshold tests only long edges. Inspect the full distribution for oversampling and undersampling.

| Stop | Meaning | CLI exit |
|---|---|---:|
| `interior_satisfied` | All volume edges passed the upper length test. Fixed edges may still fail | 0 |
| `guard_limited` | Validated mesh with residual long volume edges after guards and cleanup | 0 |
| `round_limit` | Another full split round was available beyond the specified round budget | 2 |
| `cell_limit` | The proposed round would have exceeded the tetrahedron budget | 2 |
| Exception | Invalid request, unavailable backend, resource failure or failed consistency check | 1 |

Budget stops return the last complete validated mesh. Cleanup is skipped on those stops. A seed or mandatory subdivision already exceeding the limit is rejected. The default ceiling is 2,000,000 cells and 64 rounds. Use `max_cells` consistently during preparation, binding and adaptation for larger budgets. The implementation caps each input array and the cell budget at 50,000,000 entries. Available physical memory may impose a substantially smaller limit.

## Algorithm and source map

1. [Prepare and bind](src/plan.cpp). Normalize orientations, check unique vertices, match internal faces with opposite winding and check each requested surface vertex link. Build the [field index](src/field.hpp) once. Map seed hull faces directly to contiguous target patches. Adjacent cells use the same deterministic triangulation of split interior faces. For [complete midpoint subdivisions](src/layers.hpp) of the original seed surface, carry each level into the cells touching the surface. Shared edges get consistent cuts. Each fully split tetrahedron receives eight children with a choice among three central diagonals. `midpoint_levels` records the completed levels. Other compatible face patches, including uniform refinements of an already irregular patch, use a general fan from an admissible corner or a new center. The fan is also available when the layer construction cannot meet the cell budget or pass a local orientation test. Deep subdivision of irregular patches may give poor size and shape near the surface.
2. [Refine](src/refine.hpp). Each live cell marks volume edges longer than 1.6 times the local target by default. The test uses the linear field on each unsmoothed seed subdivision. An edge with one fixed endpoint can be cut up to 60% of the way from that endpoint. A local spacing and shape test can veto a split. The normalized determinant is six times signed volume divided by the cube of the longest edge. The default minimum split threshold is 0.027, tightened to 0.035 away from long constrained edges and to 0.033 on very long constrained edges. These are local tests. Pre-existing or mandatory cells can have smaller scores.
3. [CPU](src/cpu.cpp) and [GPU](src/gpu.cu) workers aggregate vetoes and vote for the longest legal edge, breaking ties by endpoint IDs. A split requires agreement of its entire edge star. Compact the active cells by prefix sums, retaining stable mesh order. A cell with no possible local split freezes its incident candidates. `scanned` counts work-list entries and `dense` counts cells a full scan would visit.
4. [Short-edge cleanup](src/contract.hpp) can replace a free vertex star by a fan from a neighbor, subject to orientation, volume, shape and new-edge checks. [Ring exchanges](src/reconnect.hpp) replace configurations of three or four cells. These local operations require successful refinement and preserve the prescribed triangles. Setting `short_ratio=0` disables contraction. Setting `exchanges=0` disables ring exchanges.
5. [Placement](src/place.hpp) runs over independent vertex colors. The default uses four sweeps and a final angle correction. The CUDA option assigns a warp to each vertex. Both backends reduce contributions in the same groups and order. `sweeps=0` disables topology cleanup and all placement, preserving a subdivision of the seed. Topological edits and movement may cross seed cell interfaces, so additional material interfaces would need explicit protection.
6. [Validation](src/validate.hpp) checks the resulting orientation, edge and face incidence, requested boundary, uniqueness, normalized determinants, aggregate volume and remaining long edges. `min_quality` is the minimum normalized determinant. The independent benchmark also measures dihedral angles, mean ratios and lengths at common volume locations.

The [dense reference](tests/oracle.cpp) rebuilds all split candidates and constructs both children explicitly. Other tests cover [near-threshold decisions](tests/screen.cpp), [geometry and backend parity](tests/core.cpp), the [C ABI](tests/abi.c) and [NumPy ownership](tests/binding.py). Exact agreement is tested on specific inputs and builds. It is not guaranteed on arbitrary floating-point toolchains.


## License and dependencies

This release is source-available under the [MIT + No Claude license](LICENSE), `LicenseRef-MITNC-1.0`. Review the full text, including Section 2, before using or redistributing it. [Third-party notices](THIRD_PARTY.md) describe the optional runtimes and build dependencies. The included examples use synthetic data.
