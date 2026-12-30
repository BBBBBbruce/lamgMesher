# lamgMesher v0.5.3

**Static tetrahedral mesh adaptation**  ·  Linux x86-64  ·  C++17, C, NumPy, CUDA

![Sections through the synthetic connecting link](example.svg)

首次使用推荐下载[完整包](lamgMesher-v0.5.3-linux-x86_64.tar.gz)。含全部源码、两套 CPU 和两套 CUDA 构建、示例与校验工具。所有示例均使用合成数据。需要已有四面体网格、兼容的指定三角面和目标边长场。不能直接输入任意 STL。

```sh
sha256sum --check --ignore-missing SHA256SUMS
tar -xzf lamgMesher-v0.5.3-linux-x86_64.tar.gz
cd lamgMesher-v0.5.3-linux-x86_64
./verify.sh cpu
```

See [the kit guide](QUICKSTART.md) for installation and hardware choices. The full kit runs in place. Each smaller binary package can also be extracted directly into its own directory. Refer to its `README.md`. For other environments, use the [source archive](lamgMesher-v0.5.3-source.tar.gz). Build with CMake 3.20+ and C++17. To run a compiled command-line binary you need compatible Linux system libraries. The optional Python interface also requires NumPy.

| Download | Contents |
| --- | --- |
| [All-in-one kit](lamgMesher-v0.5.3-linux-x86_64.tar.gz) | Source, four installed prefixes, checks, optional installer |
| [Source](lamgMesher-v0.5.3-source.tar.gz) | CPU, optional CUDA, bindings, CMake project, tests and examples |
| [CPU](lamgMesher-v0.5.3-linux-x86_64-cpu.tar.gz) | GCC 13 with OpenMP |
| [CPU, GCC 15](lamgMesher-v0.5.3-linux-x86_64-cpu-gcc15.tar.gz) | GCC 15 with OpenMP |
| [CUDA SM 75](lamgMesher-v0.5.3-linux-x86_64-cuda-sm75.tar.gz) | CPU and CUDA for compute capability 7.5 |
| [CUDA SM 120](lamgMesher-v0.5.3-linux-x86_64-cuda-sm120.tar.gz) | CPU and CUDA for compute capability 12.0 |

[Initial comparisons](INITIAL.md) · [SHA-256 checksums](SHA256SUMS) · [Build manifest](BUILDINFO.json) · [License](LICENSE) · [Third-party terms](THIRD_PARTY.md) · [Changes](CHANGELOG.md)

Compare the SHA-256 of the downloaded archive to the corresponding entry in a trusted copy of the checksum list. A checksum is an integrity check. These archives are unsigned. Check each license before redistributing. The lamgMesher code is source-available under MIT + No Claude (MITNC-1.0).
