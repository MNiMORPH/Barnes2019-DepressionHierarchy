# Review of the depression hierarchy: report

**STATUS: COMPLETE** (2026-12-28, branch `network-hierarchy`; local, not pushed). Answers `HANDOFF_DH_REVIEW.md`.

**The commit to vendor is now `0a3796da`** (since the review: the cell lists of `RELEASE_PLAN.md`, part 2h; at the end of the review it was `f80ac9d4`). It replaces the tag `geographic-tie-rule` (`58810f9`), whose headers have the
first two defects below. Three of the seven headers changed: `radix_heap.hpp`, `dephier.hpp`, and a comment in `sill.hpp`.
On input without negative zero and without NaN, the hierarchy is the same as at the tag, but for the leaf named in one
rare case: "Settled: the numbering of the leaves could decide", below.

## What now exists

1. **A check of the rules that shares no code with the library** (`tools/rules_check.py`, test `rules_from_scratch`). Every
   earlier test compared builds that share `sill.hpp`, `flood_order.hpp`, and `ConstructHierarchy`. This one is written from
   the four rules as stated. For each small map it predicts every cell's leaf depression, finds every depression's lowest
   way out by brute force over all crossings, and holds the library's labels, sills, sill cells, spill targets, cell
   counts, volumes, kinds of exit, and counts of ties to that.
2. **The rules' code is right, as far as that check can see.** On 297,000 small maps (rasters and networks with exits; with
   no ties, and with ties everywhere), the library as tagged failed none.
3. **The defects that it and the larger runs found are fixed**, each with a test that fails without the fix.
4. **The comparison of a tiled build with serial is stricter**, and all of it has run on this code. It found a fifth
   defect, in which the numbering of the leaves decided something. That is settled too.

## The defects, all fixed

| | what happened | where | commit |
|---|---|---|---|
| 1 | **Negative zero.** A flat with cells at 0.0 and at -0.0 made a depression without depth, and the tiled builds differed from serial. The queue gave -0.0 a lower key than 0.0, though the two are equal. Rounding makes -0.0 (numpy rounds -0.04 to it), so this is ground near sea level. | library, `radix_heap.hpp` | `b1db971` |
| 2 | **NaN on land.** The raster build took it without a word. A negative NaN came first in the queue and took real land into a depression with no pit elevation and no volume. The network build already refused NaN; the raster build does now. | library, `dephier.hpp` | `53b0dd9` |
| 3 | **NoData that is NaN.** The programs took such cells for land, because NaN equals nothing. `dephier.exe` then stopped for want of an ocean, or crashed. | programs, `tools/dh_read.hpp` | `fe787fe` |
| 4 | **The comparison with serial.** It crashed on a map of 12 million cells (652,000 depressions): it called itself once for each level of the tree. And it did not compare the sill cell or the leaf that each depression spills into, which are what the rules for ties decide. | test harness, `tools/dh_canonical.hpp` | `14aca40` |

## Settled: the numbering of the leaves could decide

**What happened.** Where two outlets have the same sill in every key (level, ground beyond, rim cell, cell beyond),
`ConstructHierarchy` put them in the order of the labels of the leaves that they come from. Its comment said that this
changed only the numbers of the merged depressions. In one case it changed more. When three or more full depressions
spill in a ring, the second of the pair that merges goes back over the first one's sill, and the leaf that it is said to
spill into (`geolink`) is the leaf that the first one's outlet came from. If two leaves of the first touch that rim cell
alike, the label picked one. Serial numbers leaves by the elevation of their pits and the tiled builds number them tile by
tile, so the two could differ.

**How often.** On the large map rounded to 0.1 m: 1 of 651,995 depressions. The sill is the cell in row 853, column 1991,
at 68.3 m, and the two leaves have their pits in the next row, at columns 1989 and 1992. On the Minneopa DEM at any rounding, on the
fixtures, and on the hard grids: none. The stitch and the MPI program both reported that map as differing from serial,
once the comparison held spill targets.

**What it changed.** Which of two leaves of one depression, both already full, the spill is first sent into. Labels, sills,
sill cells, and volumes are the same. No effect on where water ends up is expected; that is not measured.

**Shown to be the cause.** The same leaves and outlets, numbered in reverse, give the other tree (`build/handoff-checks/permute.cpp`
on `big_dm.tif` there; that folder is not in git). With that last tie
settled by anything that numbering cannot change, the two numberings give one tree.

**Settled (Andy, 2026-12-28): the pit cell of the leaf.** "Because the three-way tie is so rare, it's hard for me to justify
adding additional information around it. I would use the leaf's pit cell, and then, if the pit cells are also the same,
document the exception and the fact that it can be based on the pit numbering." Between outlets that are equal in every key
of the sill, the leaf with the lower pit cell comes first (`f80ac9d4`). This is the one place where a pit decides anything.
**The exception that remains:** leaves with one and the same pit cell fall back to their labels. No flood here makes such
leaves. A caller that builds a tree from leaves without pit cells gets one that can depend, in that rare case, on how it
numbered them. The alternative that was not taken: the cell that the water leaves as a third cell in every sill, 4 bytes
more for each outlet.

## What was run, on which code

On the tag (`58810f9`):

- `ctest`, 50 of 50, from a fresh build.
- `rules_check`: 297,000 maps, none failing. Of nine deliberate errors put into the rules' code, it fails eight. The
  ninth, which pair of a ring of depressions merges first, it leaves open by design.
- The library's counts and marks of "decided by position" against an independent count: the same on 60,000 rasters.
- Stitch and MPI against serial: the 377 comparisons of `once.sh` each, the 1,560 runs of `hard.py`, and the Minneopa DEM
  as measured, at 0.1 m, and at 1 m. All match.
- The sill cell of every pair of depressions, tiled against serial (`DH_AUDIT_VS_SERIAL`): the same in 423 runs on grids
  full of ties, and in all 2,567,827 pairs of the large map below.
- A synthetic terrain of 12 million cells (4000 by 3000), as it is and rounded to 0.1 m, in 8 tiles: labels, flow
  directions, tree, and volumes match serial, by the comparison as it then was.
- The thread sanitizer test (`mpi_thread_safety`): passes.

On the final code (`f80ac9d4`, with the pit cell settling equal outlets):

- `ctest`, 53 of 53, in Release and with assertions on.
- `rules_check`: 30,000 more maps, with zero and negative zero mixed in; none failing. Maps of that kind fail the tagged
  library 4,692 times in 6,000.
- With the stricter comparison, which holds sill cells and spill targets too: `once.sh` 377 of 377 for stitch and for MPI;
  all 1,560 runs of `hard.py`; Minneopa as measured, at 0.1 m, and at 1 m; the large map as it is and rounded to 0.1 m,
  in 4 tiles (stitch) and in 8 (MPI). All match serial.
- The same leaves and outlets of the large rounded map, numbered in reverse: one tree.

Before the pit cell was in, on `53b0dd98`: the build takes as long as it did at the tag (`dephier_stats.exe` on Minneopa at
1 m, one thread, five runs each: 0.31 to 0.36 s at the tag, 0.31 to 0.33 s after). Not timed again since.

## The orientation of the map (Andy's question, 2026-12-28)

**What the ground decides does not depend on orientation.** A map was built in all eight orientations (mirrored east to
west, north to south, and with rows and columns exchanged, in every combination). On 8,000 small maps in the 7 other
orientations each, the 43,456 cases with nothing marked as decided by position kept their hierarchy, and every cell that
changed depression in the others is marked, or drains to a place that changed (`by_position_test`).

**What position decides changes with orientation, as it must:** it is the land itself that is turned, and another cell is
then the northernmost. On the Minneopa DEM (921,471 land cells), cells that go to another depression:

| orientation | as measured | to 0.1 m | to 1 m |
|---|---|---|---|
| mirrored east to west | 0 | 16,167 | 96,847 |
| mirrored north to south | 147 | 35,714 | 417,171 |
| half turn | 147 | 47,627 | 432,779 |
| rows and columns exchanged | 127 | 12,011 | 273,608 |
| quarter turn | 127 | 25,286 | 303,250 |
| quarter turn the other way | 35 | 26,542 | 331,227 |
| exchanged and half turn | 35 | 39,422 | 358,133 |

As measured, position decided 37 sloping cells and nothing else, and at most 23 of 21,584 depressions differ in sill, size, or
volume. At 1 m it decided 18,170 sloping cells, 5,003 flats, and 1,657 ways out, and up to 47% of the land changes hands.

**How a raster is stored does not change the answer.** The same terrain (Minneopa at 1 m) stored with its rows from the
south, or its columns from the east, is refused. Made north-up by the command that the refusal prints, it gives the same
labels, the same map and table of ties, and the same graph, file for file. A rotated raster must be resampled, which makes
another terrain.

## Fragile, and left as it is

- **A flat is one place because the queue is a stack within one elevation.** `radix_heap.hpp` sorts the cells of an
  elevation once, and takes what arrives later at that elevation from the top. That is what makes the flood finish a flat
  before it takes the next place. The order in `flood_order.hpp` alone would not: a queue that kept that order strictly
  would split flats. The header says so, and `rules_check` and `tiled_drainage_test` fail if it changes (tried: 823 of
  3,749 maps, and 2 of 5 test cases).
- **Which child is the left one, and the pit cell of a merged depression, follow the numbering of the leaves**, and serial
  and tiled builds number them differently. From reading the code; no comparison includes them. A caller should not give
  either a meaning.
- **Where position decides and one of the equal places is a flat, the flat's position is that of the cell through which it
  drains**, and not that of its own nearest cell. It is a convention within a convention, and the counts of ties include it.
- **An exception inside a parallel loop** (a label that is not allowed, in `FloodAndAssignDepressions`) ends the program
  and cannot be caught. From the original code.
- The undefined-behavior sanitizer still reports the shift in `radix_heap.hpp:130`, as before.

## Not checked

- WTM, by Andy's word: its fixtures, and Fill-Spill-Merge on these rules.
- Which pair of a ring merges first, against anything independent. It is a convention, and `by_position_test` counts it.
- MPI on more than one node, and any map above 12 million cells. The comparison program holds the whole map and the
  serial build, so it cannot run at the scale that the distributed build is for.
- `rules_check` reads maps of up to 16 by 16 cells. What only a large map can do wrong is left to the comparisons with
  serial, which share the rules' code.

## Is it ready to be the final version?

The code is. Nothing in this review found it doing anything other than what the four rules say, on input that the rules
cover, and with the pit cell settling the one tie that they left to a label, every build gives one hierarchy. What stands
between this commit and a final version is not in this code: WTM's run on it, and the decisions listed in
`HANDOFF_DH_REVIEW.md` under "Open, for Andy to decide" (the cell lists that WTM asked for, water out of the records,
the changelog, the citation file, the merge).
