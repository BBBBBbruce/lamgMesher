# Attribution and dependencies

lamgMesher v0.5.3 is distributed under [MIT + No Claude, MITNC-1.0](LICENSE). The identifier is `LicenseRef-MITNC-1.0`. The text comes from the [frozen v1.0 license](https://github.com/the-shop/mitnc/blob/5230ebdd3ca877695d18482a0c079fd1074df595/LICENSE) with the copyright notice for lamgMesher contributors. The project is source-available. Section 2(c) addresses independent users. The license applies to the project authors' work. Third-party components retain their own terms.

The source distribution contains the C++17 implementation, optional CUDA kernels, an optional Python binding, local tests and synthetic examples. It contains no production meshes, trained weights, external meshing executables, package managers or vendored meshing libraries. Neither Gmsh, HXT, TetGenBR nor fTetWild is a build or runtime dependency of this version. Gmsh and fTetWild are external reference tools used in a separate evaluation. The bundled link is an original, synthetic CAD example. Its input tetrahedra were generated offline with Gmsh 5.0.0. No Gmsh code is included.

## Build and runtime requirements

- CMake is a build tool. See the [CMake license](https://cmake.org/licensing/). CPU builds use a C++17 toolchain and its runtime. The parallel build uses OpenMP. Linux builds with GCC link system libraries including libstdc++, libgcc and libgomp. See [GCC runtime terms](https://www.gnu.org/licenses/gcc-exception-3.1.html) and the notices supplied with the compiler and operating system.
- Optional NVIDIA GPU builds require a supported NVIDIA driver. Rebuilding them also requires a compatible CUDA Toolkit. The distributed GPU binaries use NVIDIA runtime components in compiled form. The NVIDIA components are subject to the [NVIDIA CUDA Toolkit terms](https://docs.nvidia.com/cuda/eula/index.html). Use those components only as incorporated into this application. No rights to the SDK or its components are provided by the lamgMesher project license. The binary distribution includes the applicable toolkit notice in the GPU package. The SDK, compiler, driver, and standalone runtime libraries are not bundled.
- The optional Python examples and binding use [Python](https://docs.python.org/3/license.html) and [NumPy](https://numpy.org/doc/stable/license.html). Install those separately. Native C++ and C use requires neither package.

Use the original terms and the included notices when distributing copies. Consult the actual license texts for their scope and restrictions.
