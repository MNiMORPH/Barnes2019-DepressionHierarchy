# The order of equal-elevation cells: report

**STATUS: IN PROGRESS**

Work order: `HANDOFF_FLAT_ORDER.md`. Started 2026-12-26 on branch `network-hierarchy`, from `e9a6d83` (its code is that of
`897297e`, which WTM vendored).

## Baseline, at 897297e

A leaf holds nothing when its sill is at the elevation of its own pit. Counted before any change:

- 28 raster fixtures: 111 leaves, 11 of them of no depth (`kerry_test10` 3, `kerry_test11` 3, `kerry_test12` 4,
  `kerry_test4` 1).
- 400 random tied 30 x 30 grids with ocean cells at any level: 38,489 leaves, 3,817 of no depth.
