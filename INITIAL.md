# lamgMesher v0.5.3 · Initial comparisons

Use the default path for speed. Add `--delaunay` to prioritize local empty-sphere legality while keeping the same vertices and boundary triangles. These are engineering observations on previously seen inputs. The input meshes are private. The included connecting link is synthetic.

## Same requested edge length · 50 production meshes

| Method | Median time | Edge error | Volume sizing error | First percentile of minimum dihedral angles |
| --- | ---: | ---: | ---: | ---: |
| lamgMesher CPU, 12 threads | 31.70 ms | 15.12% | 14.92% | 17.96° |
| Gmsh 5.0.0, 8 threads | 52.36 ms | 79.66% | 113.10% | 15.75° |
| Gmsh 5.0.0, 32 threads | 65.82 ms | 79.67% | 113.19% | 15.67° |

The default engineering build was faster on 38 of 50 parts against 8-thread Gmsh, with a median paired speedup of 1.76×. Against 32 threads it was faster on 41, with a median paired speedup of 2.19×. The packaged CPU build reproduced all 50 default vertex arrays and tetrahedral connectivities exactly. Timings are from the engineering run on a Ryzen 9 5950X, six warm in-memory calls per setting. Times include input preparation and returning arrays. Both start with a surface and size data. lamgMesher also reuses the available seed mesh. Gmsh generates a new volume with algorithm 11 and a background PostView.

Both passed geometry checks. All 50 lamgMesher results retained long edges (`guard_limited`). The two methods produced about 7.53 million and 0.91 million tetrahedra in aggregate. Gmsh had a better median worst angle (7.77° vs 6.67° at 8 threads). Sizing uses the median absolute relative length error over unique non-surface edges at their midpoints, or the mean of the containing cell's six lengths at 8,192 common volume probes. Lower is better. Neither measures FEM solution error.

**Similar achieved sizing.** An offline sweep adjusted Gmsh's field scale, scoring against the original field. Only 6/50 parts were within five percentage points on both errors. lamgMesher was faster on all six with a median paired ratio of 6.36×. Search time is excluded. Only one pair also met the angle and mean-ratio tolerances. This small subset does not support a general speed claim.

**fTetWild.** An earlier CLI run on the same 50 input files returned 40 meshes within the 120 s and 3 GiB per-call limits. Of these, 34 passed the relaxed surface and volume screen. None kept the exact fixed triangulation. Those 34 had a better low-tail mean ratio (0.604 vs 0.369), comparable edge errors (14.34% vs 14.46%) and volume sizing errors of 14.95% vs 13.23% on covered locations. Its median CLI time was 68.30 s, including file I/O. The boundary policies, coverage and timing interfaces differ.

### How to read the three-way plot

The [chart](docs/comparison.png) and [CSV](docs/comparison.csv) restrict every method to the 34 parts that passed the fTetWild screen. The table above uses all 50. For each metric the point is the median across parts and the interval spans the 25th to 75th percentiles. For angles we first take each tetrahedron’s minimum dihedral angle, then the first percentile within each mesh.

On the 34 parts, the median tetrahedron counts were 104,384 for lamgMesher, 18,936 for Gmsh and 70,896 for fTetWild. The methods did different amounts of work. The lamgMesher and Gmsh times exclude creation of the input field and seed. Each fTetWild time is a single command-line run with up to eight threads, including startup and file I/O. The time ratios do not measure a speedup at equal accuracy.

### Part 16 mesh sections

The [side-by-side figure](docs/sizing-section.png) shows the first recorded default CPU mesh from lamgMesher, the first 8-thread Gmsh 5.0.0 mesh and the single fTetWild output for the same requested field. The seed geometry derives from the landscape phone stand in [Thingi10K](https://github.com/Thingi10K/Thingi10K), file 843549, Thing 512350.

The left view in each pair cuts through the middle of the part’s thickness. The right view cuts across the bend at the dashed line. We chose the second plane by taking the largest seed section among 82 evenly spaced candidates across two axes. Every method uses the same two planes and color scale. Each polygon takes the mean of its parent tetrahedron’s six edge lengths divided by the target length at the average of the polygon vertices. A value of 2× means the edges are twice as long as requested on average.

The percentages below the meshes summarize the whole volume. At each sample we divide the containing tetrahedron’s mean edge length by the local target, subtract one and take the absolute value. We report the median as a percentage. Both fixed-surface meshes covered 8,192 samples. The fTetWild surface changed and covered 8,142. For this example we use those same 8,142 samples for all methods. The multi-part chart uses each output’s covered samples and aggregates repeated calls.

## Release build · six production parts

The local Delaunay pass reduced strict violations on all six parts. Their median share of interior faces fell from **13.43% to 10.32%**. Coordinates, prescribed triangles and minimum normalized determinant were preserved to numerical precision. The CPU pass raised total time to a median 1.81× the default on the 5950X. It can add tetrahedra. It does not certify a global constrained Delaunay mesh.

| Host and GPU | CPU | CUDA refinement | CUDA refinement and placement |
| --- | ---: | ---: | ---: |
| Ryzen 9 5950X · RTX 2070 SUPER | 20.18 ms | 20.68 ms | 27.91 ms |
| Ryzen 9 9950X · RTX 5090 | 15.17 ms | 15.74 ms | 19.61 ms |

These are default-path median times across six parts, three warm calls each with 12 host threads. The two largest cases started from the same inputs on both systems. On the 9950X, hybrid CUDA reduced their CPU medians from 126.4 and 121.3 ms to 85.7 and 86.2 ms. CPU was competitive on the smaller parts. These measurements include geometry checks and transfers. The optional local flips run on the host in all modes.

