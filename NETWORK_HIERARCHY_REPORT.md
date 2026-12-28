# Depression hierarchy on a network of cells: plan and report

**STATUS: COMPLETE** (2026-12-26, branch `network-hierarchy`, from `ada1460`; local, not pushed)

Answers `HANDOFF_WTM_NETWORK_HIERARCHY.md`.

**Since then:** cells of equal elevation are taken in another order (`include/dephier/flood_order.hpp`), so that a flat
does not make depressions of no depth. See `FLAT_ORDER_REPORT.md`, whose top names the commit to vendor. The numbers
below are from before that change, at `897297e`.

## What now exists

- `include/dephier/network_hierarchy.hpp`: `GetNetworkDepressionHierarchy`, the depression hierarchy of any network of
  cells, with exits, per-cell area, and the kind of exit by which each cell's runoff and each depression's spill leave.
- `include/dephier/network_of_cells.hpp`: a list of rectangular cells, or a raster, as such a network.
- `include/dephier/sill.hpp`: the one rule for which way a full depression spills where sills tie. The raster, tiled, MPI,
  and network builds all use it.
- `tools/network_hierarchy_test.cpp` (CTest `network_hierarchy`): 17 cases, built without GDAL.

A full depression spills over its lowest sill and, where sills tie, toward the lower ground beyond, whatever box the
terrain was cut out with.

## What shows it

| check | before (WTM's code, or this repository's old rule) | now |
|---|---|---|
| one terrain in 12 boxes, 2304 cells: cells whose hierarchy differs from the first box | 1677 to 1855 | 0 |
| the same: cells that leave by another exit | 29 to 213 | 0 |
| a raster as a network against `GetDepressionHierarchy`: fields, labels, receivers, volumes | | equal to the last bit |
| WTM's 15 test landscapes against WTM's own code | | 14 equal to the last bit; 1 depression in `minneopa8` differs, an exact tie (sill 302.318542 m; now to 302.130188 m, before to 302.260895 m) |
| every depression's way out against brute force on terrain full of ties (9594 merged depressions among them) | 907 merged ones not by their own best way, with one global order | 9 (see "The rule", below) |
| tiled and MPI against serial, flat replay, every fixture and split | 146 of 146 each | 146 of 146 each |
| the same on 20 random grids of whole-number ground, 3 splits | 59 of 60 each | 60 of 60 each |
| `ctest`, in release and with assertions on | 31 of 31 | 32 of 32 |

The brute-force check lists every pair of touching cells across a depression's edge and shares no code with the assembly.
Address and undefined-behavior sanitizers are clean on the new test, but for a shift in `radix_heap.hpp:130` that was
there before (its result is multiplied by zero, so it does no harm; not changed).

**Each test was shown to bite**, by taking one mechanism out of a copy of the headers and running the test on it:

| taken out | cases that fail |
|---|---|
| the ground beyond, as a key | Minneopa case, two rim cells, two-wide sill, exits, own best way out, brute force |
| the crossing's direction (the handoff's key) | two rim cells, two-wide sill, exits, exit of the crossing, brute force |
| every key but elevation | the 12 boxes, Minneopa case, own best way out, brute force |
| each depression's own choice (one global order) | own best way out, brute force |
| exits ahead of cells of the same level | the flat that reaches an exit |
| area in the volumes; area in the children's share | the outline worked by hand |
| the check that connections run both ways; that every depression has a way out | what is refused |
| the exit read from the crossing | exit of the crossing |

`mpi_*` and `stitch_*` cases: one changed. `stitch_decomp_diagnostic` moved from split 2 to split 4 of `kerry_test4`,
because it needs a split that differs from serial with as many nodes, and split 2 no longer is one. Without the replay the
stitch matches serial on 165 of 186 fixture and split combinations, as before, and every volume is right.

**Cost.** On 2000 x 2000 cells of white noise (820,000 depressions, far more than real ground), the flood's time is within
the noise of this laptop and the assembly takes 1.1 to 1.8 times as long (0.6 to 1.4 s against 0.5 to 1.0 s). There are as
many outlet records as before, at 20 bytes instead of 16, plus 8 for each during the assembly.

## The rule, and where it departs from the handoff

The handoff (4.1, 4.2) proposed one key for a meeting of two depressions, the lower of the two cells that touch, and one
sort of all meetings. Both were built and both send water the wrong way in cases that real ground has:

1. **What lies beyond a sill depends on the side the water comes from.** Where the neighbor owns the rim cell, the lower
   of the two cells is ground that the water has just left. On `0 2 6 5 4 3 6 4 0` the lake went to the side that falls
   to 4 m, not 2 m, whichever way round the strip was laid. So each pair keeps one sill for each direction.
2. **Ways out of different depressions must not be ranked against each other.** A neighbor whose best way out leads
   *into* a depression was joined to it first, and the depression's own water followed. Found at cell 206 of
   `minneopa8`: to 299.881 m, with 299.771 m beside it. So each full depression takes the first of its own ways out.

Where the water of three or more depressions goes round in a ring at one elevation, a binary tree can give only one of a
merging pair its own best way. Those are the 9.

## Choices for Andy to confirm

**Confirmed, all five (Andy, 2026-12-26: "Confirm all five; vendor a pinned copy and integrate it").**

1. The ground beyond is compared by elevation, not slope.
2. After that, ties go to the lower cell number, then the lower pit cells. Position only, and the same in every box.
   *(Since 2026-12-28 the cell just beyond the rim instead of the pit cells.)*
3. Between exits that agree in level and cell, the smaller kind. In WTM's numbering that is the coast, as now.
4. Ground, or the level of an exit, that is not a number is refused. WTM does not check.
5. The network's records are extensible, and the shared `Depression` did not grow. WTM derives its record from
   `NetworkDepression` and adds `wtd_vol`, `wtd_only`, and `is_full` (`water_vol` is there already). The reason: the
   distributed build holds one record for every depression of a global tree.

## For WTM

Names, all in `richdem::dephier`:

| WTM now | here |
|---|---|
| `wtm::hierarchy_of_network(net)` | `GetNetworkDepressionHierarchy<Record>(net)`; `Record` defaults to `NetworkDepression` |
| `check_network` | `CheckNetwork` |
| (inside `hierarchy_of_network`) | `CalculateNetworkVolumes` |
| `SurfaceNetwork`, and its fields | the same, with one more: `ocean_kind`, the kind that an ocean cell counts as (was `COAST`; must be set if there are ocean cells) |
| `NetworkHierarchy`, and its fields | `NetworkHierarchy<Record>`, the same fields |
| `ExitKind`, an enum | `exit_kind_t`, a `uint8_t`; `NO_EXIT` = 0. The enum and `booked_over_boundary` stay in WTM's adapter |
| `NetworkCell`, `NO_RECEIVER`, `DRAINS_OUT` | the same |
| `ListedCells`, `Exit` | the same (`ListedCells` has `ocean_kind` too) |
| `network_of_places`, `network_of_cells`, `network_of_raster` | `NetworkOfPlaces`, `NetworkOfCells`, `NetworkOfRaster` (the first and last take the ocean's kind) |
| `coast()`, `catchment_boundary()`, `outlet()` | stay in WTM's adapter |
| `BuildHierarchyFromOutlets` | `ConstructHierarchy` |

What to watch for when it goes in:

- **Labels are unsigned here** (`uint32_t`; WTM's are `int32_t`). `NO_VALUE` is 4294967295, not 2147483647, and so are
  `NO_RECEIVER` and, one less, `DRAINS_OUT`. Comparisons with a signed number or with -1 need a look.
- **Two siblings can have different `out_cell`s**, at the same `out_elev`, where sills tie. Code that reads one sibling's
  sill for both would be wrong there.
- `spill_leaves_by` comes from the crossing that the spill takes. WTM looks it up among the sill's neighbors afterwards,
  which names another exit in some ties.
- `total_elevation` is not filled in for a network.
- The refusal of water with no way out ends at "neither an ocean cell nor an exit". WTM's hint about outlets and closed
  outlines is about its mask, and belongs in the adapter.
- The handoff warned that the heap here takes exits last among equals. It takes them first (`flood_order.hpp`), which is what is wanted; the flat-exit test shows it.
- `below_cell` is not kept: once the first three keys agree it cannot change the hierarchy.
- WTM's `model: separate` uses the raster entry point with row areas, `my_cells`, and `final_label`, which this
  repository's raster path does not give. Through `NetworkOfRaster` it can have all three.

Not run here: the Minneopa Creek DEM itself, on several boxes. Its cut DEM and mask are on Agate, and WTM's session has
the tools to compare before and after.

## The plan, as it was before the work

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
