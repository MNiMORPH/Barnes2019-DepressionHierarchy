# Toward a release of the depression hierarchy: plan

**STATUS: IN PROGRESS** (2026-12-28, branch `network-hierarchy`, code at `f80ac9d4`; local, not pushed)

**The next action:** Andy answers the four decisions still open in part 1. Parts 2 to 4 do not wait for them, but for his word to start.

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

## 1. Decisions

**Settled by Andy, 2026-12-28:**

- **The release provides everything that WTM needs**, and WTM is to take a parsimonious, well-reasoned depression hierarchy as its
  input, not have this one bent toward it. So the cell lists (below) are in this release.
- **It is 2.0, and starts as a beta.** How far it breaks `v1.0`: the call is the same (`GetDepressionHierarchy(dem, label, flowdirs)`)
  and a depression's record has the same 16 fields, so code written for `v1.0` compiles. What it gets back differs wherever
  the ground ties (which depression owns level ground, pits of flat floors, the tree at tied sills), no depression is without
  depth, and NaN ground and rasters that are not north-up are refused. The same input giving another answer is the larger
  break for a code that results are published from: hence 2 and not 1.1. Upstream's `master` is 72 commits past `v1.0` with no
  tag of its own.
- **The open issues are gone through before the release** (table below).
- **Authors: Barnes, Callaghan, Wickert.** The history of the repository names no one else.

**Still open:**

1. **Stored water in the depression records.** A record holds two volumes: `dep_vol`, what the depression can hold, and
   `water_vol`, what is in it now. The second has been there since `v1.0`. Nothing in this library reads or writes it;
   Fill-Spill-Merge does, and WTM uses it in 114 places. Proposed: take it out of the record here. A hierarchy is then a
   statement about the ground alone, the same for every state of the water, and a model keeps its water in a record of its
   own that it derives from this one, as WTM already does for three other fields. Cost to WTM: one more field in its own
   record.
2. **The form of the cell lists**: each depression's cells in filling order, with groups of equal elevation marked. WTM
   asked what form they take, and has not been answered.
3. **Where the release lives**: on the MNiMORPH fork alone, or also offered upstream. And which repository the DOI badge in
   the README belongs to.
4. **The distributed build in this release**: as the two command-line programs that it is (`dephier_mpi.exe`,
   `dephier_stitch.exe`), documented as such, with no interface for another program to call. The library of it is part 5.

**The open issues, as read on 2026-12-28. Closing one needs Andy's word.**

| issue | what it asks | state | proposed |
|---|---|---|---|
| 1 | flow directions on flats, distributed, in memory that goes with the boundary | done since July, by the record in `ENHANCEMENTS.md` (ENH-1); the issue's text still says deferred | close |
| 3 | the same depression for every cell of a flat, however the map is cut | done: a flat is decided once (`tools/dh_drainage.hpp`), and labels equal serial in every comparison | close |
| 4 | the replay of flats, rank by rank | obsolete: the replay is retired | close |
| 5 | point the richdem submodule back at upstream once its fix is merged | **the fix was merged upstream** (r-barnes/richdem#100, 2026-12-02) | do now: task 2g |
| 6 | the pit of a flat floor in the middle of it | a proposal; it would move every such pit | decide during the beta; it changes results, so not after 2.0 |
| 7 | ties by the lower pit | a record of what was tried | close as not planned |

Upstream (`r-barnes`) has three open issues of its own (2, 8, 9); they matter if the release is offered there.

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
| g | Point the richdem submodule at upstream, which now has the fix that the fork was pinned for (issue 5). Then a fresh clone, and the whole suite. | removes a dependency on a personal fork |
| h | The cell lists (decision 2), once their form is agreed. | WTM needs them |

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
is yes, WTM vendors once more for it. The cell lists cost WTM nothing until it uses them.

**A dependency instead of a copy** (a git submodule at a release tag) is right once the release is tagged: from then on the
interface holds still, and a copy only adds a step. That is the serial library, which is all that WTM calls today.

**The parallel build as a dependency** is part 5: a later release.

## 7. The release itself

Each step needs Andy's word in the message that asks for it: merge `network-hierarchy` into `master` (no squash); push; the
version in `CMakeLists.txt`, `CITATION.cff`, and `CHANGELOG.md`; the annotated tag; release notes, approved; push the tag; the GitHub
release, which is what a DOI is made from.
