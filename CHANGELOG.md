# Changes

## v0.5.3

This is the first packaged release of the standalone adapter in the 0.5 series. The standalone input is a compatible surface and tetrahedral seed with a vertex-based target length field. It preserves the required triangular surface. The C ABI remains at version 1.

- Added a synthetic connecting link and an optional local Delaunay pass on the final vertex positions. The CLI, C++, C and Python interfaces expose the before and after counts.
- Parallelized seed checks and lookup grid construction while retaining input order. Added optional threaded preparation to the public C interface.
- Reduced memory traffic in CPU edge voting, adjacency construction, and final placement. A runtime AVX2 path processes four incident tetrahedra together. There is a scalar fallback for high valence and processors without this feature.
- Reused scratch storage in GPU refinement. Specialized placement kernels use small groups of lanes and cache incident cells. The hybrid path leaves placement on the CPU.
- Buffered the ASCII Medit writer. Added CLI help, version and build-feature queries, a versioned CMake package, reusable C and C++ examples, and a synthetic field example with no dataset download.
- Kept binary64 geometry, the split rules, element guards, cleanup passes and bounded termination. Print the stop label and the residual long-edge counts when evaluating results.

The previous internal engineering milestones used the names v5.2 and v5.3. The public package number is v0.5.3. The speed work corresponds to the latter milestone. A seed-based adapter does not reconstruct unstructured triangle soups, and repeated calls on a plan do not transfer solution fields or implement transient coarsening.
