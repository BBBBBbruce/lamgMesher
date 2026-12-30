# lamgMesher v0.5.3 for Linux x86-64

This package adapts an existing tetrahedral mesh to a target **edge length** in the same units as the coordinates. It preserves a compatible prescribed triangulation. All input and output used below is local. The example is synthetic. There is no model download, CAD reader or linear solver.

## First mesh

Run the commands from the extracted package root. The examples write to a fresh temporary directory.

```sh
sha256sum -c SHA256SUMS
./bin/lamg-mesh --version
./bin/lamg-mesh --features
work=$(mktemp -d)
demo=share/lamgMesher/examples
./bin/lamg-mesh cpu "$demo/link.lmg" 2000000 64 4 --delaunay > "$work/link.mesh"
```

The example concentrates tetrahedra near the large bore of a synthetic connecting link. Omit the trailing --delaunay to use the faster default. With this option the host tries local flips and reports strict empty-sphere violations before and after. It retains vertex positions and can leave violations.

The mesh goes to standard output. A single JSON record goes to standard error on a completed call. `interior_satisfied` means no remaining long volume edges. `guard_limited` means that the algorithm left long edges in place to preserve its safeguards. Both return zero. Check `long_boundary` and `long_interior` for either status. Exit 2 means a partial output due to a round or cell limit. Exit 1 indicates an input or execution error. Discard its output.

In a GPU build use `cuda` for GPU refinement and host placement. Use `cuda-place` to also move free vertices on the GPU. The latter can cost more than host placement. The CPU handles topology and final checks on all paths. `--features` describes the build. It does not initialize a device or prove driver compatibility. The host cap defaults to at most 12 OpenMP workers.

## Verify the extracted installation

With Python 3.8 or newer, the standard-library check reads the actual Medit output, confirms the prescribed boundary, checks positive orientation, interior face incidence and the volume relative to the seed link. Add `--numpy` to compare the binding to the CLI. Add `--gpu` on the correct CUDA build to include both GPU modes. The latter requires a compatible device. A CPU-only build rejects this flag.

```sh
python3 -B share/lamgMesher/examples/verify.py
```

## Interfaces

- C++ projects can use `find_package(lamgMesher 0.5.3 CONFIG REQUIRED COMPONENTS core)` with the installation prefix in `CMAKE_PREFIX_PATH`. Link `lamgMesher::core`. The CUDA static library needs a compatible CUDA development toolkit. Use `examples/client` under the share directory.
- For a C project use component `c` and link `lamgMesher::c`. See `examples/c-client`. The shared library uses ABI 1. `include/lamg_c.h` describes ownership.
- For Python, install NumPy in a Python 3 environment. Use the binding from this package and an explicit shared library path.

```sh
python3 "$demo/quickstart.py" "$PWD/lib/liblamg.so" --threads 4
python3 "$demo/link.py" "$work/field.npz"
python3 share/lamgMesher/lamg_mesh.py "$work/field.npz" "$work/result.npz" \
  --library "$PWD/lib/liblamg.so" --threads 4
cmake -S "$demo/client" -B "$work/client" -DCMAKE_PREFIX_PATH="$PWD"
cmake --build "$work/client"
ctest --test-dir "$work/client" --output-on-failure
```

## Input contract

`LMG1 M F N T` starts a plain-text input. Supply M triples of boundary coordinates, F triples of zero-based surface indices, N rows of seed xyz and positive target edge length, and T quadruples of zero-based seed indices. The output uses one-based Medit indices. NumPy packets store these arrays as `b`, `t`, `p`, `h` and `c`. The result stores `x`, `c`, `t` and `stats`.

Use a valid conforming tetrahedral seed. Every boundary vertex must remain in the target surface. A seed surface edge can remain intact or be subdivided by midpoint bisection. Additional vertices in a seed face must form a complete, consistently oriented planar triangulation of that face. The algorithm retains the target triangles. It cannot repair arbitrary CAD or change the surface across a seed edge. The checks do not certify absence of all possible global intersections. Oversized prescribed edges may make the requested sizes infeasible. Use normal coordinate scales and avoid extreme offsets.

See the source distribution for build instructions, numerical tests and implementation details.

lamgMesher is source-available under [MIT + No Claude (MITNC-1.0)](https://github.com/BBBBBbruce/lamgMesher/blob/v0.5.3/LICENSE). Read the [third-party notices](https://github.com/BBBBBbruce/lamgMesher/blob/v0.5.3/THIRD_PARTY.md) before redistributing the binaries. Offline copies of `LICENSE` and `THIRD_PARTY.md` are in the package root.
