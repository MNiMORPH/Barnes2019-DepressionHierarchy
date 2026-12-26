# Depression hierarchy on a network of cells: plan and report

**STATUS: IN PROGRESS** (started 2026-12-26, branch `network-hierarchy`, from `ada1460`)

Answers `HANDOFF_WTM_NETWORK_HIERARCHY.md`. The plan is first; the log below it grows as each step is done.

## Plan

One rule for which of two connections is the lower, defined once and used by the raster, tiled, MPI, and network
builds; then the network build on top of the shared hierarchy assembly.

1. **The rule** (`include/dephier/sill.hpp`, new). A `Sill` holds `out_elev`, `below_elev`, and `out_cell`, with one
   `operator<` in that order. `SillBetween` makes one from two touching cells. `Outlet` can be made only from a `Sill`,
   so a site that forgets the lower ground does not compile.
2. **The raster path** uses it in the flood and in the sort of the outlets. `OutletLink` orders its two labels, so each
   meeting is held once.
3. **The tiled and MPI tools** use it in `tools/dh_outlets.hpp`, in the message between ranks, and in the merge on rank 0.
4. **The shared assembly accepts richer records.** `ConstructHierarchy` takes any record derived from `Depression`, so
   the network's records carry area and cells, and WTM's can carry its water fields, without making the raster and
   distributed records larger.
5. **The network build** (`include/dephier/network_hierarchy.hpp`, new): WTM's flood ported step for step, exits as
   opaque tags, volumes weighted by area.
6. **The network builders** (`include/dephier/network_of_cells.hpp`, new): a list of rectangular cells, and a full
   raster, as a network.
7. **Tests** for each item in section 5 of the handoff, each shown to fail without what it tests.
8. **Documents**: README, ENH-4, ENH-5, RICHARD_REVIEW_NOTES item for the tie rule, and WTM's list of names.

Not in this job: a distributed network build, any change to WTM, area weighting on the raster path.

## Baseline, before any change

- `ctest`: 31 of 31 pass.
- Tiled against serial, with the flat-partition replay, every fixture at splits 2, 3, 5, 7, 2-4-6, 20, and 78: 146 of 146
  `STITCH-MATCH` and 146 of 146 `MPI-TREE-MATCH`. The other 57 combinations put a split at or beyond the grid's width.

## Log
