# Sections 1 and 2: implementation plan and scope

Existing files are read-only for this work. Reuse:

- `reconstruction`: data validation, loading, anchors, inverse solve and derivative stencils.
- `measurements_to_rays`: calibrated displacement CSV conversion.
- `demo`: known examples and height bounds, never truth in real-data plots.
- `reconstruction_to_stl`: physical-grid triangulation, STL writer and quality checks.

New pure modules: `layers.py` (pointwise interior geometry), `forward_engine.py`
(pruned, batched structured-mesh ray tracing with smooth normals), `validation.py`
(comparison metrics), `io_adapters.py` (memory uploads and inverse wrapper),
`export.py` (temporary STL export), and `viz.py` (Spanish Plotly figures).
`main.py` owns Streamlit state, explicit solve buttons, cached forward calculations
and downloads. Tests belong exclusively in `app_tests/`.

Implement and test the two named product sections, as confirmed by the user.
STEP/CAD input, best-effort STEP export, index sweep, password access and portable
deployment artifacts are now implemented. CAD uses independent tessellated faces
or shells, explicit registration and a complete triangle-AABB BVH; it does not
pretend that STEP tessellations preserve the structured ray correspondence.
Dependencies live inside `app/`; the root requirements delegates to that list.
User and technical documentation is indexed by the root README and grouped in `docs/`.
Synthetic test numbers describe this model,
not measurement or manufacturing accuracy. Protected research files and their
tests remain untouched. Container execution must be verified with an active
Docker daemon; local HTTP and static deployment tests cannot certify image builds.

The first windshield example is retained exactly. Stronger presets now require
overlapping global Z bounds; app/curved_reconstruction.py reuses the paper's PDE
cost with an ordered-height coordinate, and app/geometry.py validates unfolded
faces/positive per-ray separation and closes their perimeters without assuming
a horizontal global slab. The protected research inverse/STL modules remain
unchanged. Isolated face views use only a display reference-plane translation.
