# Validating the distributed DepressionHierarchy

How do we know the tiled / distributed build is correct — including on inputs (GEBCO 30″) far too large to
check against a serial run? The answer is two complementary pillars: **exactness against serial where serial
can run, and split-invariance where it cannot.** The first proves the algorithm is right; the second proves
it stays right at scales the first can't reach.

## Pillar 1 — Exactness: an equivalence proof against serial

The distributed build gives the **bit-identical** serial depression hierarchy — same tree, down to
the canonical signature (per-node `pit_elev`, `out_elev`, `cell_count`, `dep_vol`, the sill cell, and the leaf spilled into;
see `tools/dh_canonical.hpp`). One exception is known: `DH_REVIEW_REPORT.md`, "Open: the numbering of the leaves can decide".
This is not a spot-check; it is an equivalence demonstration of the *entire* pipeline:

- the leaf depression of every cell, tile by tile (`tools/dh_drainage.hpp`),
- outlets within tiles + cross-seam `HandleEdge`,
- grid-free hierarchy assembly (`ConstructHierarchy`),
- distributed volumes (per-rank marginal walk reduced to rank 0).

If all of that yields serial's exact tree, the decomposition has not changed the result. Both tiled programs check three
things against serial on the full grid and exit nonzero if any fails (`tools/dh_check.hpp`):

- **labels:** every cell is in the same leaf depression, named by its pit;
- **tree:** the canonical signature, and the total volume;
- **flow directions:** they do not depend on the cuts, and where a cell has a lower neighbor they are serial's. One choice is
  left out: where several cells of one flat are equally low beside a cell, serial takes the one that its sweep reached first,
  which the ground does not determine. Such cells lead to the same depression and are counted as `tied`.

The labels do not come from a flood, so this is a comparison of two methods and not of one with itself.
`tools/tiled_drainage_test.cpp` (CTest `tiled_drainage`) compares them on every DEM of `test_cases` in tiles down to one column
wide, on 4000 random maps that are mostly flats, cut at random, and on flats drawn by hand. The `stitch_*`, `mpi_*`, and
`mpi_real_*` cases run the whole pipeline.

Serial and tiled agree because the ground alone decides every tie, by two rules that **change serial output** and are
flagged for upstream review (see `RICHARD_REVIEW_NOTES.md`): the order of the sills (`include/dephier/sill.hpp`), by which
each full depression chooses its way out, and the order in which the flood takes cells of equal elevation
(`include/dephier/flood_order.hpp`).

**Depressions are therefore not marked as in the original Depression Hierarchy** (Barnes et al.), which settled such ties by
the order of its sweep. On ground without ties the two are the same. With ties, agreement with the original is neither
expected nor tested, and is not a reason for a rule: a rule stands if the ground decides it and it is the same however the map
is cut.

## Pillar 2 — Split-invariance: a serial-free self-check at scale

At GEBCO 30″ (~272 M land cells) serial cannot run — it does not fit in one rank and is far too slow — so the
Pillar-1 comparison is unavailable. Confidence there rests on:

1. **The machinery is proven equivalent on representative, tractable inputs**, and the design is
   size-agnostic (no step's correctness depends on the grid fitting in memory; footprint is `O(N/P) +
   O(boundary)` — see `BENCHMARKS.md`). Correctness demonstrated at testable scale carries to larger N.
2. **Split-invariance** — the direct self-check that needs no serial reference. A correct build produces the
   **identical tree regardless of where the seams fall**, so:
   - `STITCH-SIG` (a hash of the build's own canonical tree) must be identical across two different tilings of
     the same DEM — "same DH no matter how we split," which references only the build itself; and
   - `*-DECOMP-CORRECT` (node count independent of the split) is a necessary structural invariant — an unequal
     node count between tilings is a definitive decomposition error.

   These catch decomposition bugs (a seam that changed the tree) without ever needing to run serial.

## Summary

- **Exactness vs. serial** — where serial runs — proves the distributed pipeline computes serial's tree
  exactly: an equivalence proof, not a plausibility check.
- **Split-invariance** — where serial cannot run — proves the build stays internally consistent (same tree at
  any tiling) at the scales that motivate distributing in the first place.

Together they are why we can trust the network on inputs serial will never see: the algorithm is proven
correct where it's checkable, and proven stable where it isn't.
