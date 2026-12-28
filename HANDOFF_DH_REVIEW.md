# Handoff: check the depression hierarchy before a final version

**STATUS: ANSWERED** by `DH_REVIEW_REPORT.md` (2026-12-28). From the session that wrote the code to a new one on another model.

## The task

Andy wants fresh eyes on the depression hierarchy (DH). Check it independently, and tell him what is wrong, what is fragile, and
whether it is ready to be a final version. **DH only: do not build, run, or change the Water Table Model (WTM) yet.** Its
session has not been told about the tag, and that too waits for Andy.

Form your own view of the code before you read "Where the author already looked", at the end.

## State

- Branch `network-hierarchy`. The code to check is the tag `geographic-tie-rule` (`58810f9`); only this file is newer.
- The tag is pushed to `origin` (MNiMORPH). The branch is not. `master` on GitHub is at `63399d9`, and the tag is 41 commits ahead
  of it: `git diff 63399d9 geographic-tie-rule -- include` is about 1,000 new lines.
- Branch `pit-tiebreak` is a trial that was not adopted (issue 7). Leave it.
- Nothing is running.

## What the code is meant to do

`FLAT_ORDER_REPORT.md` (its top part) has the rules, and `include/dephier/sill.hpp` and `flood_order.hpp` define them:

1. Water goes to the lowest ground beside it.
2. A flat is one place, both when a depression claims it and when water crosses it as a rim.
3. An exit is ground at its own level, with no precedence.
4. Where the ground ties, position decides: the northernmost, then the westernmost. The code goes by cell number, and callers
   number their cells in that order.

These should hold too:
- Raster, network, tiled, and MPI builds give one hierarchy, however the map is cut. One freedom is allowed: among equally low
  cells of one flat, a flow direction may differ from serial.
- No depression has zero depth.
- Every choice that position made is counted and mapped (`tools/dh_by_position.hpp`, `ChoiceByPosition`).

**Settled by Andy; report a problem, but do not reopen them as taste:** the four rules; elevation and not slope beyond a sill; no
use of pits; a binary tree with one way out for each depression; and that agreement with the original DH where there are
ties is not a reason for anything.

## Where to read

| file | what it holds |
|---|---|
| `include/dephier/dephier.hpp` | the raster flood; `ConstructHierarchy`, which every build shares |
| `include/dephier/sill.hpp`, `flood_order.hpp` | the rules for ties |
| `include/dephier/network_hierarchy.hpp`, `network_of_cells.hpp` | the hierarchy of any network of cells, with exits |
| `tools/dh_drainage.hpp` | tiled: each flat decided once, each cell's depression without a flood |
| `tools/dephier_mpi.cpp`, `dephier_stitch.cpp`, `dh_outlets.hpp`, `dh_flats.hpp` | the distributed build and its in-process twin |
| `tools/dh_by_position.hpp`, `dh_read.hpp` | the counts and maps of ties; the refusal of rasters that are not north-up |
| `tools/*_test.cpp` | the tests |

## Build and run

    B=/some/new/folder; cmake -S . -B $B -DUSE_GDAL=ON -DCMAKE_BUILD_TYPE=Release && cmake --build $B -j 8
    export LD_LIBRARY_PATH=/usr/lib/x86_64-linux-gnu      # else Anaconda's libstdc++ is found first
    (cd $B && ctest -j 8)

Do not trust `build/*.exe` in the checkout: they are old. The larger comparisons and their grids are in `build/handoff-checks/`,
which git ignores:

    export B K=$PWD/build/handoff-checks
    bash $K/once.sh $B/dephier_stitch.exe; bash $K/once.sh $B/dephier_mpi.exe    # 377 lines each; no line may say DIFFER
    python3 $K/hard.py                                                           # 1,560 runs; every exit must be 0
    $B/dephier_mpi.exe $K/minneopa_dem.asc -99999 425,850,1275                   # also minn_01.dem and minn_1.dem

The paths in those two scripts were changed for this handoff, and they have not been run since.

## What has been checked, and at which commit

At `58810f9` or its code: `ctest` 50 of 50, in Release and with assertions on; tiled and MPI equal to serial on Minneopa as measured
and at 1 m; 30,000 small random maps turned by 180 degrees.

At `c9d94bee` only, before the lists of tied choices were added to `ConstructHierarchy`: the 1,560 runs of
`hard.py`, and Minneopa at 0.1 m.

Just before `c9d94bee`, by the same rules but with the seeds of the flood in another order: the 377 comparisons of `once.sh`, for
stitch and MPI. (`FLAT_ORDER_REPORT.md` puts these at `c9d94bee`, which is not exact.)

## What has not been checked

- An independent review. That is this task.
- The full comparisons on the tagged code. The session began to and was stopped before it ran.
- The thread sanitizer since the tiled build was rewritten; MPI on more than one node; any map larger than Minneopa (925,955
  cells) since then. The global 30-arcsecond grid (933 million cells) is what the distributed build is for.
- WTM's own fixtures with exits at the catchment boundary, and Fill-Spill-Merge on these rules. Not now: see the task.

Known and left alone: the undefined-behavior sanitizer reports one shift in `radix_heap.hpp:130`, from the original code. In 9 of
8,976 merged depressions of a brute-force check, the two were not each other's best way out: they come from rings of
three or more, which a binary tree cannot show.

## Open, for Andy to decide

- WTM asked for each depression's cells in filling order, with groups of equal elevation marked. Not built, and its form is
  not agreed. If it belongs in the final version, it comes before it.
- Whether `Depression` should stop holding water (`water_vol`), so that the graph is read-only once built.
- Issues 3 and 4 look answered or obsolete now that the replay is retired. Issue 6 (the pit in the middle of its floor) is a
  proposal for discussion.
- Before a version tag: a changelog, a citation file, and the merge into `master`.

## How to work here

Commit each logical change locally, with a test that is shown to fail without the fix. Never push, tag, merge, release, or
close an issue without Andy's explicit word in his current message. Never squash. He cannot see rendered markdown in replies:
plain prose, the outcome first. American English, no em-dashes.

## Where the author already looked

Read this after your own pass. Most effort went into flats that seams cut, ties between sills, and rings of depressions. The author's
own mistakes, found by tests, timing, or Andy: a claim that moving the pit changes nothing, which was false on `master`;
an order of the seeds that made level ground 40 to 60% slower; and a count of tied sloping cells that was twice too high.
The tests compare builds that share `sill.hpp`, `flood_order.hpp`, and `ConstructHierarchy`, so an error in those three would
show in none of the comparisons between builds.
