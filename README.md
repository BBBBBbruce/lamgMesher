# lamgMesher

lamgMesher is a fast, robust library for generating and refining tetrahedral meshes. You can easily integrate it into [Python](docs/GUIDE.md#python-and-numpy), [C++](docs/GUIDE.md#c-api) or [C](examples/c-client/main.c) projects.

To tetrahedralize the volume inside a closed surface mesh, supply a [compatible coarse tetrahedral mesh](docs/GUIDE.md#input-contract) and a target edge length at each of its vertices. Both the CPU and CUDA backends preserve your surface triangles.

[Download v0.5.3](https://github.com/BBBBBbruce/lamgMesher/releases/tag/v0.5.3) · [User guide](docs/GUIDE.md) · [Benchmarks](INITIAL.md)

![Cutaways of a gear, a flanged elbow and an impeller. Gold triangles form the surface. Blue faces reveal the tetrahedra inside.](docs/tetrahedra.png)

## Build and run

You’ll need CMake 3.20 or newer, OpenMP, and a C/C++ toolchain with C++17 support. Run these commands from the project root.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target lamg-mesh --parallel 4
./build/lamg-mesh cpu examples/link.lmg --delaunay > link.mesh
```

[Preview the refined mesh](docs/link.svg) or open `link.mesh` in a Medit viewer. The [`guard_limited` status](docs/GUIDE.md#interpreting-the-result) means the mesh passed validation with some long edges remaining.

**Starting from STL?** Use a tool such as Gmsh to create a coarse tetrahedral mesh from the closed surface. Pass that mesh and your target lengths to lamgMesher as an [LMG1 file](docs/GUIDE.md#plain-text-command-line) or [NumPy arrays](docs/GUIDE.md#python-and-numpy).

## How it works

Prepare the seed mesh once and bind the surface triangles you want to keep. You can then [reuse the plan](docs/GUIDE.md#python-and-numpy) to try different target lengths.

![One prepared seed and fixed surface feed two independent refinements, each with its own sizing field.](docs/refinement-plan.png)

- **Predict split quality.** The parent’s volume and two longest edge lengths give the lower of the two child shape scores for any midpoint cut.
- **Skip finished cells.** The refiner stops revisiting tetrahedra that have no legal cut. Across 50 production parts, this saved a median **80.1% of cell visits** compared with scanning the whole mesh each round.

<details>
<summary>How do neighboring tetrahedra agree on a split?</summary>

Every tetrahedron sharing an edge must accept the cut and choose it over the other candidates. CPU and CUDA use the same voting rules.

![Split an edge only if it passes every local quality check and every incident tetrahedron chooses it. Otherwise veto or defer the cut.](docs/edge-vote.png)

</details>

**Before an FEM solve**, use [`--delaunay`](docs/GUIDE.md#local-delaunay-improvement) to check every interior face and try local flips without moving vertices. The pass cannot guarantee a fully Delaunay mesh. [Inspect `after_violations` and check for nearly flat tetrahedra](docs/GUIDE.md#before-an-fem-solve).

[Read the illustrated technical note (2-page PDF)](docs/lamgMesher-v0.5.3.pdf) for the proof, the voting rules, timing results and Delaunay checks.

## Comparison with Gmsh and fTetWild

Green cells have an average edge length close to the target. Orange and red cells are too coarse.

![On the same phone stand, median sizing error was 15.0% for lamgMesher, 74.1% for Gmsh and 129.2% for fTetWild.](docs/sizing-section.png)

On [this phone stand](INITIAL.md#part-16-mesh-sections), lamgMesher matched the target more closely but used more tetrahedra. The difference in sizing error between lamgMesher and fTetWild was smaller across the full comparison.

<details>
<summary>See results across 34 parts</summary>

lamgMesher and Gmsh passed the geometry checks on all 50 parts. The chart compares the 34 that fTetWild also passed. On those parts, lamgMesher had the lowest median volume sizing error and fTetWild had the best first-percentile dihedral angle.

![Sizing error, dihedral angles and time across 34 parts. Only the fTetWild timings include startup and file I/O.](docs/comparison.png)

[50-part benchmark summary](INITIAL.md) · [Chart data](docs/comparison.csv)

</details>

## Research and contact

lamgMesher grew out of Zhiyuan Zhang’s work in [Kartic Subr’s Timely Approximations Group](https://homepages.inf.ed.ac.uk/ksubr/) at the University of Edinburgh. Our paper [*Learned Adaptive Mesh Generation*](https://arxiv.org/abs/2505.20457) describes how to predict target edge lengths from a coarse Poisson solution.

Zhiyuan Zhang developed lamgMesher while working at LiftAI in Shanghai.

[liftai2024@gmail.com](mailto:liftai2024@gmail.com) · [MIT + No Claude license](LICENSE) · [Changelog](CHANGELOG.md)

## How to cite

If you use the software, please cite the version you ran.

> Zhiyuan Zhang. 2026. [*lamgMesher*, version 0.5.3](https://github.com/BBBBBbruce/lamgMesher/releases/tag/v0.5.3). Computer software.

If you also use the learned sizing method, please cite [*Learned Adaptive Mesh Generation*](https://arxiv.org/abs/2505.20457).

[BibTeX for both references](docs/citations.bib) · [Software citation metadata](CITATION.cff)
