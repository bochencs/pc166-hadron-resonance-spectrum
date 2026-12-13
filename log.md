# PC-000166 · Reproduction log

2026-12-13 · CPython 3.13.13 · mpmath 1.3.0. Inputs: the task's
`tests/verifier/statement.md`, `d200.json`, `records.json` and `check.py`.

1. Solved for the four Cartesian interval transitions. Direct rounding of the
   horizontal coordinates to `[7141117, 7146260]` at vertical bounds
   `[-58900, -54300]` did not separate the contour. Increasing the right bound
   by one unit passed. The score improved from the initial candidate 5300 to 5144.
2. Official replay of the 44-byte file certified winding one on both contours
   and excluded cancellation. The L3 verdict is preserved in `check_output.txt`.
3. Independently contracted four corner roots into open unit cells. Verified
   all 64 parameter cells, derivative signs and the vertical span. The true
   integer geometric optimum is 3559.
4. Replayed 4,195 blocked integer-edge point probes and two short segments
   through the original interval routine. The sharp checker lower bound equals
   the accepted width 5144; the frozen reference width is 126000.

SHA-256:

```text
4a03a8eb3f51ddc312a02116b7e86812310446f33fd59075a36bfd130a89a4ac  check.py
167670e6565f5e44a6f15b63c974a02cc42aad02b56650faea5dac23463eaa41  records.json
97c9998ea07b2ee62560f7acd7b9cd54a2292eea93fe37b18ea6d2107817855c  d200.json
50d4d55c336d1ea9222dffa9b8a0d9f8bfd8862f977a0a9cacc2e7acb46f8ee0  submission/pole_box.json
```
