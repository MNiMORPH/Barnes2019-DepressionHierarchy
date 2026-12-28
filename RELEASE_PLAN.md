# Toward a release of the depression hierarchy: plan

**STATUS: IN PROGRESS** (2026-12-28, branch `network-hierarchy`, code at `f80ac9d4`; local, not pushed)

**The next action:** Andy answers the decisions in part 1. Parts 2 to 4 do not wait for them, but for his word to start.

## Where it stands

The rules for ties are final and the code does what they say (`DH_REVIEW_REPORT.md`). Checked on this code:

| check | result |
|---|---|
| `ctest` from a fresh clone, Release | 53 of 53 |
| `ctest` with assertions on | 53 of 53 |
| built with `-DUSE_GDAL=OFF` | the 5 library tests pass; the other 48 need GDAL and are not built |
| `rules_check`, which shares no code with the library | 0 of 28,136 maps fail (and 0 of 297,000 at the tag, without the later fixes) |
| stitch and MPI against serial, sill cells and spill targets included | 377 of 377 each; 1,560 hard grids; Minneopa at three roundings; 12 million cells |
| real MPI, 4 processes, Minneopa at 1 m | labels, flow directions, tree, and volumes match serial |
| thread sanitizer test | passes (run at the tag) |
| eight orientations of a map | only what is marked as decided by position changes |

Not yet a release: nothing downstream has run on it, the interface has two open questions, and the repository still reads
as the 2019 manuscript's with notes of this work on top.

## 1. Decisions that are Andy's

Each one fixes what the release contains. The first two decide whether the interface can be frozen.

1. **Water out of the depression records?** `Depression::water_vol` makes the graph something that a model writes into. Taking it
   out breaks every caller, WTM and Fill-Spill-Merge included, so it belongs in this release or in none soon.
2. **The cell lists that WTM asked for** (each depression's cells in filling order, groups of equal elevation marked). An addition, so it can
   come in this release or in the one after without breaking anything. Its form is not agreed with WTM.
3. **What the release is called and where it lives.** It breaks the interface of `v1.0` (`Outlet` holds a `Sill`; hierarchies differ
   wherever there are ties), so by number it is 2.0.0. On the MNiMORPH fork alone, or also offered to `r-barnes` upstream
   (`RICHARD_REVIEW_NOTES.md` was written for that)? The DOI badge in the README belongs to some repository's Zenodo link; which
   one, and whether the fork has one, is not known here.
4. **Is the distributed build part of what is released?** It exists as two programs that hold the whole map and check themselves
   against serial (`tools/dephier_stitch.cpp`, `tools/dephier_mpi.cpp`). It is validated, and it is not a library that another
   program can call. Proposed: release it as it is, named as tools, and make the library of it a later release (part 5).
5. **The open issues.** 1, 3, and 4 are about the replay, which is retired: close, or rewrite? 6 (the pit in the middle of its floor)
   changes every pit of a flat floor, so if it is wanted it comes before the release. 7 is a record. 5 waits on upstream richdem.
6. **Authors and citation** for `CITATION.cff`.

## 2. Code to firm up

Small, and each with a test. None changes a hierarchy.

| | task | why |
|---|---|---|
| a | A label that is not allowed is thrown from inside a parallel loop (`dephier.hpp`), which ends the program. Count and throw after the loop, as NaN is now. | a caller cannot catch it |
| b | The shift in `radix_heap.hpp` that the undefined-behavior sanitizer reports. | so the whole suite can run under the sanitizers with no known exception |
| c | `CMakeLists.txt`: a project version; `USE_GDAL` declared here and not only inside richdem's file; install rules for the headers (now only three programs are installed). | what a dependent project needs |
| d | `run_tests.sh` calls `./a.out` on each fixture and checks nothing. Remove it, or make it run `ctest`. | it reads as the way to test |
| e | The four notes with questions that the first authors left in `dephier.hpp` (lines 567, 665, 735, 896). Answer each or keep it, visibly. | they are open questions in a released header |
| f | A raster build in double precision. The library is templated on the elevation type and every test uses `float`. | untested path |

## 3. Tests to add or run

| | test | state |
|---|---|---|
| a | **WTM on these headers**: its own fixtures, with exits at the catchment boundary, and Fill-Spill-Merge. | not run; the one check by code that the DH work did not write. See part 6 |
| b | The whole suite under the address and undefined-behavior sanitizers, GDAL programs included. | only the library tests so far |
| c | The thread sanitizer test again, on the final code. | passed at the tag |
| d | A map of about 100 million cells on this machine (46 GB; 12 million cells took 1.7 GB with both builds held): tiled against serial, and the same tree at two tilings. | not run |
| e | More than one node, on Agate, at a size that serial cannot hold: the same tree at two tilings. | needs Andy's word |
| f | Real MPI in `ctest` on fixtures with ties (now two tests, on a map with none). | to add |
| g | Continuous integration: the 5 library tests and the GDAL suite on each push. There is no `.github` folder. | to add; acts once pushed |
| h | Another compiler. Only g++ 13.3 is installed here. | needs clang, or CI |
| i | `dephier_paper_tests.exe` on the paper's inputs: does it still do what the manuscript says? | not run since the rules changed |
| j | `rules_check` on 300,000 maps of every kind, as a script to run before a release (the test in `ctest` runs 6,000). | run by hand in the review; to script |

## 4. Documents

| | task |
|---|---|
| a | `CHANGELOG.md`, with what breaks against `v1.0`: `Outlet` and `Sill`; ties; pits of flat floors; the refusal of NaN and of rasters that are not north-up. |
| b | `CITATION.cff`. |
| c | `README.md` re-led: what this is now (raster, network, tiled), the four rules in one place, the by-position outputs, and the manuscript as its origin. It still opens as the 2019 paper's repository. |
| d | One page that states the rules, to cite from code and reports. They are now at the top of `FLAT_ORDER_REPORT.md`, under a title about something else. |
| e | What is stale: `BENCHMARKS.md` (5 mentions of the replay), `ENHANCEMENTS.md` (22), `RICHARD_REVIEW_NOTES.md` (4). Reframe, or move to `archive/` with the three handoffs and their reports. |
| f | A note for whoever moves from `v1.0`: what to change in calling code, and that hierarchies differ where the ground ties. |

## 5. After this release: the distributed build as a library

What WTM would need before it could take a parallel depression hierarchy as a dependency, and none of it exists:

- an interface in `include/`, without the serial build and the comparison that the two programs carry;
- tiles of a **network** with **exits**: the tiled build takes a full raster with an ocean, and WTM's hierarchy is of a list of land
  cells with exits at the catchment boundary and outlets;
- cuts in both directions (now columns only), and a run on more than one node.

## 6. WTM

**Re-vendor now, at `f80ac9d4`.** The rules are final, the headers are reviewed, and WTM's run is test 3a: it is on the path to the
release, not after it. It replaces `114326d`. What WTM will meet: `Sill` has `onto_cell`; the pit of a flat floor is its
northernmost cell; flats go to the lower ground; an exit has no precedence; NaN ground is refused in a raster too. If decision 1
is yes, WTM vendors once more for it, and that one costs WTM work. Decision 2 costs WTM nothing until it uses the lists.

**A dependency instead of a copy** (a git submodule at a release tag) is right once the release is tagged: from then on the
interface holds still, and a copy only adds a step. That is the serial library, which is all that WTM calls today.

**The parallel build as a dependency** is part 5: a later release.

## 7. The release itself

Each step needs Andy's word in the message that asks for it: merge `network-hierarchy` into `master` (no squash); push; the
version in `CMakeLists.txt`, `CITATION.cff`, and `CHANGELOG.md`; the annotated tag; release notes, approved; push the tag; the GitHub
release, which is what a DOI is made from.
