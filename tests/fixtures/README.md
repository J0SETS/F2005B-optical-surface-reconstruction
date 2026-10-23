# Pre-refactor reference outputs

These three NPZ files were generated from the original class-based implementation
before the functional rewrite. Each contains the full f, g, p1 and p2 arrays for
the 21-by-21 curved, planar, or seeded noisy demo (2e-3 mm position noise and
2e-5 direction-component noise; seed 7). Indices and brackets match the demos.

The regression test compares every value with an absolute tolerance of 1e-8 mm.
Do not regenerate these files with the current implementation: they are an
independent reference for preserving the original numerical behavior.
