# lamgMesher v0.5.3

**Static tetrahedral mesh adaptation** · Linux x86-64 · CPU and optional CUDA · C++17 · C ABI 1 · NumPy

[Initial comparisons](INITIAL.md) · [中文快速开始](#中文快速开始) · [Quick start](#quick-start) · [Source and reference](lamgMesher-v0.5.3-linux-x86_64.tar.gz) · [Build details](BUILDINFO.json) · [License](LICENSE)

![Actual sections of the seed and adapted connecting link](example.svg)

## 中文快速开始

输入已有的四面体种子网格、与种子兼容的指定三角面，以及种子顶点处的目标边长 `h`。坐标和 `h` 用同一单位。程序保留指定三角面，在体内细化、清理拓扑并优化顶点位置。它需要有效的种子网格，无法直接从任意 STL 曲面生成四面体。

在解压后的顶层目录运行以下命令。CPU 示例无需显卡、Python、Gmsh 或网络。临时目录里会生成一份大孔附近加密的双孔连杆网格。示例开启了可选的 `--delaunay`，统计局部空球违规并尝试换面。省略该参数可使用更快的默认路径。

```sh
./verify.sh cpu
work=$(mktemp -d)
p=linux-x86_64/cpu
"$p/bin/lamg-mesh" cpu "$p/share/lamgMesher/examples/link.lmg" 2000000 64 4 --delaunay \
  > "$work/link.mesh" 2> "$work/stats.json"
cat "$work/stats.json"
printf '%s\n' "$work/link.mesh"
```

`stop` 为 `guard_limited` 表示为了保留网格质量等约束，程序留下了超长边。即使退出码为 0，也要查看 `long_boundary` 和 `long_interior`。固定表面过粗时，目标边长可能无法满足。退出码 2 表示达到轮数或单元上限，只生成了部分结果。退出码 1 表示执行失败，应弃用输出。

CPU 默认最多使用 12 个 OpenMP 线程，可按物理核心数调整。GPU 版本分为 `cuda`（设备细化、CPU 移点）和 `cuda-place`（设备细化和移点），两者在主机上完成拓扑操作和最终检查。先测试 CPU，再在目标硬件上实测哪种模式更快。用 `./verify.sh cuda-sm120` 或 `./verify.sh cuda-sm75` 检查对应的 GPU 包。安装可选，无需管理员权限。

## Quick start

The first command above checks all file digests. To reproduce the illustration, run `python3 -B section.py "$work/link.mesh" "$work/section.svg"` after the example. The script uses the standard library to intersect both meshes with the same plane and color them by the original linear field. The bundled self-test builds a mesh from the connecting link using the selected binary. With Python 3.8+ it also inspects orientation, volume, face incidence and the fixed surface. Without Python the native smoke check runs. A compatible GPU and driver are needed for CUDA execution. You can use the extracted tree directly.

To copy a single variant to a new user-owned directory, choose one of the names below. The installer refuses to overwrite a path, performs no downloads and leaves your shell settings unchanged.

```sh
prefix="$HOME/.local/lamgMesher-0.5.3"
./install.sh cpu "$prefix"
"$prefix/bin/lamg-mesh" --version
"$prefix/bin/lamg-mesh" --features
"$prefix/bin/lamg-mesh" --help
```

| Directory under `linux-x86_64/` | Build | Intended first use |
| --- | --- | --- |
| `cpu` | GCC 13, OpenMP | CPU on Linux x86-64 |
| `cpu-gcc15` | GCC 15, OpenMP | CPU on systems with newer host libraries |
| `cuda-sm75` | GCC 15, CUDA 13.5 | RTX 2070 SUPER, compute capability 7.5 |
| `cuda-sm120` | GCC 13, CUDA 13.2 | RTX 5090, compute capability 12.0 |

Each package contains a CLI, static C++ library, shared C library, headers, CMake package, synthetic requests, examples and an optional NumPy adapter. The packages are independent prefixes. Keep the binaries, libraries, headers and scripts from one prefix together. GCC versions identify the build hosts. Running the CLI needs compatible shared libraries including the GNU C++, C and OpenMP runtimes. See [the recorded symbol versions](BUILDINFO.json) or inspect `ldd` on a trusted binary. For another Linux environment or GPU, [build from source](lamgMesher-v0.5.3-linux-x86_64.tar.gz). Static C++ clients of a CUDA build also need a compatible development toolkit.

## Use your own field

- Use an oriented, conforming tetrahedral seed. Supply its compatible fixed surface and one positive target edge length per seed vertex in coordinate units. See the [input contract](lamgMesher-v0.5.3-linux-x86_64.tar.gz). The CLI takes a text `LMG1` request, writes a Medit mesh to standard output and JSON statistics to standard error. The optional NumPy adapter takes `b,t,p,c,h` arrays.
- Pass `cpu`, `cuda` or `cuda-place` explicitly to the executable. The hybrid mode refines on the GPU and places vertices on the host. The last mode also moves vertices on the GPU. Host topology and validation work remains in each path. `--features` reports what the build supports. Use `./verify.sh VARIANT` to exercise the device.
- Check both long-edge counts after each call. Exit 0 includes `guard_limited` output. Exit 2 leaves a partial mesh at a resource limit. Discard any output on exit 1. A coarse, immutable boundary can prevent the requested size from being achieved.
- For Python, install NumPy separately and run `python3 "$prefix/share/lamgMesher/examples/quickstart.py" "$prefix/lib/liblamg.so" --threads 4`. For C and C++, see the [consumer examples](lamgMesher-v0.5.3-linux-x86_64.tar.gz) and [binary instructions](lamgMesher-v0.5.3-linux-x86_64.tar.gz).

This version supports static adaptation from a seed. It does not repair arbitrary surfaces, transfer simulation state, preserve unmarked material interfaces or solve a PDE. The example data are synthetic.

## Distribution

The project is source-available under [MIT + No Claude, MITNC-1.0](LICENSE), identified as `LicenseRef-MITNC-1.0`. Check Section 2 before redistributing. Read the [third-party notices](THIRD_PARTY.md) and the included NVIDIA terms for the CUDA variants. The project license covers the project authors' work. [Changes in this version](CHANGELOG.md) include the previous internal version labels.
