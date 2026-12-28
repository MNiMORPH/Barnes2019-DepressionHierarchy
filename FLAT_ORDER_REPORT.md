# The order of equal-elevation cells: report

**STATUS: COMPLETE** (2026-12-26, branch `network-hierarchy`; local, not pushed)

**The headers as of `edd1bc05`** (WTM is to use this repository directly, and no longer a copy: `RELEASE_PLAN.md`, part 6)
**Earlier, the commit to vendor: `0a3796da`** (Andy settled the last rule on 2026-12-28.) It replaces `114326d`, `8d10030b`,
`c7e31fb7`, `c9d94bee`, and `fbe39f56`, which is the tag `geographic-tie-rule`. Eight headers now: `filling_order.hpp` is new
(`RELEASE_PLAN.md`, part 2h), and `my_cells` is gone from the network's records. It gives the same
hierarchy as `c9d94bee`, but where the ground has negative zero or NaN: see `DH_REVIEW_REPORT.md`, which also has one
case in which a pit cell now decides which leaf is named.

**The rules.** (They are stated in full in `RULES.md`.) Three come from the ground:

1. Water goes to the lowest ground beside it.
2. A flat is one place, both when a depression claims it and when water crosses it as a rim. The ground beyond a flat rim is
   the lowest ground beside the flat.
3. An exit is ground at its own level, and has no precedence. A flat with lower ground beside it goes there.

Where these do not decide, **position** does: the northernmost, and then the westernmost, at saddles and flats alike. At a saddle it is the rim cell, and then the cell just beyond it. It is a convention:
between two sides that are the same, no rule about the ground can choose. The pits play no part, with one exception
since 2026-12-28: between outlets of two leaves that are equal in every key of the sill, the leaf with the lower pit cell
comes first (`DH_REVIEW_REPORT.md`). The code goes by cell number, so a caller must number its cells
from north to south, and then from west to east; WTM's `CellList::from_raster` does. The programs here refuse a raster that is not north-up.
The rule holds when a map is cropped, extended, or tiled. It cannot hold through resampling or reprojection, which change
the cells and so the ties.

**Where position decided** is counted and mapped by `dephier.exe` and `dephier_ties.exe <DEM> <ocean level> [prefix]`
(`tools/dh_by_position.hpp`). A caller of the library gets the choices between sills from the last argument of
`ConstructHierarchy`. On the Minneopa DEM (925,955 cells), as it is and with rounded elevations:

| decided by position | as it is | to 0.1 m | to 1 m |
|---|---|---|---|
| ways out of leaf depressions | 0 of 15,076 | 620 of 10,611 | 1,337 of 3,297 |
| ways out of merged depressions | 0 of 6,509 | 491 of 3,880 | 319 of 576 |
| which of a ring merge first | 0 | 1 | 1 |
| flats | 0 of 15,115 | 940 of 22,996 | 5,003 of 24,109 |
| sloping cells | 37 of 892,341 | 9,864 of 859,792 | 18,170 of 476,077 |

Earlier counts of sloping cells (75 and 32,379) were too high. They left out that, of equally low neighbors, the one that the
flood reached from lower ground comes first. That none is missed is tested by turning 30,000 maps by 180 degrees, which reverses
position: every change starts at a marked place, and the 23,232 maps with none keep their hierarchy. Two other ways to decide were looked at: the lower pit (issue 7, tried and
not adopted), and more than two links at a node.

Checked at `fbe39f56`, with the tools after it: `ctest` 50 of 50, with assertions on as well; tiled and MPI equal to serial on the Minneopa DEM.
Checked at `c9d94bee`: `ctest` 45 of 45, with assertions on as well; tiled and MPI equal to serial on every fixture, on 780 runs of
hard grids, and on the Minneopa DEM as it is and rounded; sills and volumes as in WTM's old code on 36 of its 37 fixtures.
What changes for WTM: `Sill` has one more field, `onto_cell`; the pit of a flat floor is its lowest-numbered cell, not its
highest.

Rule 1 was in `8d10030b`. Rules 2 and 3 are new in `c7e31fb7`: before, a lake went over a one-cell rim to 4 m instead of a wider
one to 1 m, and a flat at 5 m left by an exit at 5 m past ground at 2 m. Against `8d10030b`: 4 of 31 raster fixtures change
their tree (`kerry_test5`, `6`, `12`, `testdem10`), and 3 of 37 WTM fixtures, read as rasters, change where a lake spills
or what it owns (`golden/transient_test`, `fsm_exit_path` with the exit on the right, `fsm_cascade`). Sills and volumes agree
with WTM's old code on 36 of 37, as before. The network with catchment-boundary exits, which rule 3 is about, was not
compared on WTM's fixtures. The tiled and MPI builds equal serial everywhere. The flood takes as long as before and holds
one more number for each cell.

**Since then (2026-12-27), two changes, first in `8d10030b`.**

1. **A flat goes with the lowest ground beside it, not the highest.** Andy: "If so, lower first." This replaces choice 1 at
   the end, which he had confirmed the day before, and agrees with the rule for sills. "Beside it" is local: the ground just
   below the edge of the flat, not the pit. Measured on the 37 WTM fixtures against WTM's old code:

   | fixtures out of 37 where this agrees | `114326d` | `8d10030b` |
   |---|---|---|
   | every depression's sill level and volume | 36 | 36 |
   | every cell's first sill level | 36 | 23 |

   So the lakes are the same, and the level ground around them changes hands: in `golden/transient_test` the plain now
   drains to the sea and not to the pond, 108 of 196 cells. Expect the references of these to move where rain on level ground
   matters: `golden/transient_test`, `golden/runoff_test`, `golden/runoff_test_hi`, `fsm_exit_path` (every arm),
   `fsm_cascade`, `fsm_fullness`, `multilake`, `et_eff`, `direct_to_runoff`, `coupling_iteration`. The list under "What WTM
   should expect" below is from before this.
2. **The replay described below is retired.** The tiled and MPI builds decide each flat once (`tools/dh_drainage.hpp`) and
   equal serial without a setting; see `BENCHMARKS.md`.

What follows describes `114326d`.

Answers `HANDOFF_FLAT_ORDER.md`. **The commit to vendor: `114326d`.** The headers are now seven: `flood_order.hpp` is new.

## What now exists

`include/dephier/flood_order.hpp`, the order in which the flood takes places of equal elevation. The raster, network, tiled,
and MPI builds all use it:

1. exits;
2. cells that the flood has reached, those that it reached from the highest ground first;
3. ocean cells;
4. pits that it has not reached;

and by cell number, the highest first, only among what is still equal.

A depression is now always deeper than its sill. A flat that the flood reaches at its own level is claimed whole before any
pit on it is taken, and a pit still unclaimed then has only higher ground around its flat.

## The cause was as the handoff read it

By cell number alone, a pit whose number is above those of the flood's front was taken first and became a depression with
its sill at its own pit. On `~ 5 5 5 5 9` (`~` the ocean, at 0 m) that happens when the ocean is at the low-numbered end and
not when the strip is turned round.

| leaves, and of them those of no depth | 897297e | now |
|---|---|---|
| 27 raster fixtures in `test_cases` | 111, 11 | 100, 0 |
| 400 random grids of 8 levels, ocean cells at any level | 38,489, 3817 | 34,672, 0 |

The leaves of no depth are gone and the count of the others is unchanged.

## One key more than was proposed

WTM's agent proposed reached cells first, by cell number within each group. That was built, and it does remove the leaves of
no depth. But on WTM's fixtures many plains still changed hands. In `golden/transient_test` a pond (90 m) stands in a plain
(100 m) in the sea (0 m), and both reach the plain. WTM's heap took the cell added last, which is the one that was
reached from higher ground, so the plain went with the pond. By cell number it went with the sea: 108 of 196 cells.

So that part of the old order was not position, and it can be read from the ground in any box: the elevation that a cell was
reached from. With it as a key, on the 37 WTM fixtures that are on this machine and have an ocean (rasters as `irf.cpp`
reads them, against WTM's code at `6896f593`):

| fixtures out of 37 where this agrees with WTM's old code | 897297e | reached first, by number | now |
|---|---|---|---|
| number of leaves | 32 | 36 | 36 |
| every cell's first sill level | 20 | 23 | 36 |
| the whole hierarchy, sill cells included | 16 | 20 | 21 |

The one of 37 is `boundary_analytic/anbcN`: land at 0 m beside ocean at 0 m. The old code made it a leaf of no depth; it now
drains to the ocean, as it would by an exit at its level.

**What WTM should expect when it vendors this:**

- Back to the old hierarchy: `adaptive_water`, `variable_porosity`, `snapshot_restart`, `boundary_consistency`,
  `golden/runoff_test`.
- The same leaves, cell for cell, and the same sill levels, with another sill cell where many tie (the rule of `sill.hpp`,
  confirmed): `golden/transient_test`, `fsm_exit_path` (every arm), `fsm_cascade`, `et_eff`, `direct_to_runoff`,
  `coupling_iteration`, `lake_in_solve`, `lake_in_solve_evaporation`. A golden reference that depends on where along a level
  rim the water spills can still move.
- Still different, by position in the old code: `fsm_fullness` (two ponds of one elevation share a plain),
  `multilake` (2 cells change leaf; which lakes merge first differs for 144 cells), `golden/runoff_test_hi` (3 cells).
- Not on this machine, so not measured: the nested basin of `lake_in_solve_sills`, and the Minneopa DEM. Its two flat
  leaves (4770, 4775) and the basin's one should be gone, since no leaf can now be of no depth.

## Tiled and MPI against serial

| with the flat replay | 897297e | now |
|---|---|---|
| every fixture and split | 146 of 146 each | 146 of 146 each; 156 of 156 with the two new fixtures |
| 44 random grids at 4 splits | stitch 175, MPI 119, of 176 | 176 and 176 |
| 150 more grids of 2 to 5 levels at 4 splits | stitch 597, MPI 594, of 600 (by number, with the shared replay) | 600 and 600 |

The replay followed the new order without a change to what it guarantees. Two faults that were there before came out:

- **A pit at cell 0 was lost in the MPI replay**, because a depression was named by its pit's number and 0 is the ocean's.
  56 of the 57 MPI failures in the second row. Fixed: the replay is one function (`tools/dh_replay.hpp`) in place of four
  copies, and the ocean's name in it is not a cell number.
- **A leaf of no depth at a seam could exist in serial and in no tile**, so that its cells had no depression to go to. The rest
  of the failures. There are no such leaves now.

Without the replay the stitch and MPI builds match serial on 127 of 146 combinations (126 before; five are better and four
worse), and every volume is right. Flow directions on flats agree with serial everywhere, as before. At a seam, a cell with
two equally low neighbors can point to the other one than in serial. That was so before; it is now 375 cells over the
fixtures and Corsica's 1, against 358 and 1, and more in random noise (1824 against 1195). Following the new order there
would take a second ring of cells across each seam. Not done; the comments in `drain()` say so.

## Tests

`ctest`: 36 of 36 in release and with assertions on. `network_hierarchy` passes without GDAL, and the sanitizers are clean but
for the harmless shift in `radix_heap.hpp:130` that was there before. Real MPI on 2, 4, and 5 processes: `MPI-TREE-MATCH`.

New, all failing at 897297e: five cases in `network_hierarchy` (H; those with a map try it in all eight ways that it can be
turned and mirrored), `stitch_flat_at_seam`, `mpi_flat_at_seam`, `mpi_pit_at_first_cell`. Two more hold what was right
already: a flat that nothing reaches, and the replay on the new flat fixture. The 12 boxes: 0 cells differ.

| taken out | caught by |
|---|---|
| unreached pits after the ocean | `network_hierarchy` |
| unreached pits after reached cells | `network_hierarchy`, both `flat_at_seam` |
| the ocean after reached cells | `network_hierarchy` |
| exits first | `network_hierarchy` |
| the ground reached from: reversed, or left out | `network_hierarchy` |
| the same, in the replay only | `flat_partition_replay_proof`, `flat_label_distributed` |
| the ocean's own name in the replay | `mpi_pit_at_first_cell` |

**Cost**, 1200 x 1200 cells, one thread, best of 5: rough ground 1.29 s against 1.30 s; eight levels 0.70 against 0.80;
terraces 0.18 against 0.21; one plain 0.19 against 0.25.

## Choices for Andy to confirm

**Confirmed, both (Andy, 2026-12-26: "I'll share yes to both.").** WTM vendors `114326d`.

**Confirmed, both (Andy, 2026-12-26: "Yes to both").**

1. *(Replaced 2026-12-27: the lower ground.)* Of two fronts that reach a flat, the one from the higher ground gets it. This is what Barnes's queue did and what WTM's
   references were made with. It is not the rule for sills, by which water goes to the lower ground.
2. Land at the ocean's level beside the ocean drains to it, where the old code made it a depression of no depth.

8 of the 28 raster fixtures (Corsica among them) change their serial tree; item 5 in `RICHARD_REVIEW_NOTES.md`.
