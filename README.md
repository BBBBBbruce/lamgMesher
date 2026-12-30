# lamgMesher

lamgMesher is a fast, robust, [Python-friendly](docs/GUIDE.md#python-and-numpy) tool for refining tetrahedral meshes.

Set a target edge length at each vertex and run on the CPU or with CUDA. Your surface triangles stay fixed.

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
