# Toward a release of the depression hierarchy: plan

**STATUS: IN PROGRESS** (2026-12-30). `master` on GitHub is at `45e433f`: the whole of `network-hierarchy` with the port to RichDEM 3, fast-forwarded and pushed at Andy's word, with no tag and no release. `water_vol` is out of the record on the local branch `water-vol-out` (not pushed). WTM runs on the new hierarchy (Andy, 2026-12-29).

**The next action:** Andy's word on the branch `water-vol-out` (push, and merge into `master`), and on the version number that follows from it (part 1). Then Fill-Spill-Merge, which Andy put after the hierarchy (2026-12-30): RichDEM's is offered as r-barnes/richdem#123, and WTM's own is the WTM session's.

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
- **It is version 1.1.** Other results from the same input are not grounds for a major version: any reasonable patch changes
  results, though this change is a large one. Code written for `v1.0` compiles as it is: the call is the same
  (`GetDepressionHierarchy(dem, label, flowdirs)`) and a depression's record has the same 16 fields. What it gets back differs
  wherever the ground ties (which depression owns level ground, pits of flat floors, the tree at tied sills), no depression is
  without depth, and NaN ground and rasters that are not north-up are refused. The changelog says so. Upstream's `master` is
  72 commits past `v1.0` with no tag of its own.
- **Version 2.0 comes later** and takes what would break calling code. Its issues carry the milestone `2.0`.
- **Stored water in the records (`water_vol`) is a question for Callaghan and Barnes**: issue 8, milestone 2.0. It stays as it is
  in 1.1. Barnes agrees to taking it out (told by Andy, 2026-12-29), and notes that Fill-Spill-Merge would then need some
  rewriting, since it is what writes and reads that field. So this is work for 2.0 in two repositories, not one.
- **The distributed build goes out as the two command-line programs that it is**, though that is not needed at once.
- **The open issues are gone through before the release** (table below).
- **Authors: Barnes, Callaghan, Wickert.** The history of the repository names no one else.

**`water_vol` is out of the record (2026-12-30, at Andy's word; branch `water-vol-out`, `eb3f522`).** Nothing in this library
read or wrote it, so the change is the field, the copy of it that the MPI program sent between ranks, and a column of the
paper tests' `depstats.csv` that was always 0. Checked on the branch against `master` (`45e433f`), both built fresh:

| check | result |
|---|---|
| `ctest`, Release | 59 of 59 |
| `tools/before_release.sh` | 0 of 281,125 maps fail |
| `dephier.exe` before and after on 34 maps (the 30 fixtures and four maps of 6 to 25 million cells) | graph and sills files the same byte for byte; the 66 rasters the same in every cell, georeference, NoData, and type (as files they differ in the time and the build that RichDEM writes into them); one fixture without an ocean is refused by both |
| stitch and MPI against serial, three maps of 12 to 25 million cells in 8 tiles | all match, flow directions included |
| the MPI program on 100 million cells in 10 tiles | all match; 128.7 s, 10.0 GB |
| thread sanitizer, four fixtures in 2 to 4 tiles | no race |

The last two had not been rerun since the port to RichDEM 3. **This breaks a caller that writes `water_vol`**, which by the rule
above is what a major version is for. So either 1.1 is tagged at `45e433f` and this is 2.0, or the one release that holds
both is 2.0. Andy's to decide (below).

**Still open:**

0. **The version number**, now that `water_vol` is out: see the paragraph above.

1. **Where the release lives**: on the MNiMORPH fork alone, or also offered upstream. And which repository the DOI badge in
   the README belongs to.
2. **A beta of 1.1 first?** It was said of 2.0.
3. **Do the handoffs and their reports move to `archive/`?**
4. *(Settled 2026-12-28: issue 9, milestone 2.0, for a network caller without the raster code. WTM's vote on `water_vol` is known and is not written on issue 8. WTM's trial may start. The tiled build as a library can wait.)*

**The issues, as of 2026-12-28.**

| issue | what it asks | state | proposed |
|---|---|---|---|
| 1 | flow directions on flats, distributed, in memory that goes with the boundary | done since July, by the record in `ENHANCEMENTS.md` (ENH-1) | **closed** 2026-12-28 |
| 3 | the same depression for every cell of a flat, however the map is cut | done: a flat is decided once (`tools/dh_drainage.hpp`) | **closed** |
| 4 | the replay of flats, rank by rank | obsolete: the replay is retired | **closed** |
| 5 | point the richdem submodule back at upstream once its fix is merged | **the fix was merged upstream** (r-barnes/richdem#100, 2026-12-02) | done and pushed (`45e433f`, 2026-12-30), with a comment on the issue; closing it is Andy's word |
| 6 | the pit of a flat floor in the middle of it | a proposal; it would move every such pit | milestone 2.0 (**set**) |
| 7 | ties by the lower pit | a record of what was tried | **closed** as not planned |
| 9 | a network caller without the raster code: the core apart from the raster front end | from WTM's notes | milestone 2.0 (set) |
| 8 | should a record hold the water that is in it (`water_vol`)? | asked 2026-12-28, of no one by name. Barnes agrees to taking it out (told by Andy, 2026-12-29); Fill-Spill-Merge needs rewriting with it. The decision is a comment on the issue, naming no one (2026-12-29). **Done here** on the branch `water-vol-out` (2026-12-30) | milestone 2.0 (set); close once that branch is on `master` |

Upstream (`r-barnes`) has three open issues of its own (2, 8, 9); they matter if the release is offered there.

## 2. Code to firm up

Each with a test that failed first. None changes a hierarchy.

| | task | state |
|---|---|---|
| a | A label that is not allowed was thrown from inside a parallel loop, which ended the program. | **done** (`d2ec5b7`): refused after the loop, and a caller can catch it |
| b | The shift in `radix_heap.hpp` that the undefined-behavior sanitizer reported. | **done** (`a1726a2`) |
| c | `CMakeLists.txt` for a dependent project. | **done** (`2969579`): with `add_subdirectory` another project gets the headers alone and brings its own RichDEM; `USE_GDAL` is declared here; the headers are installed. A test configures and builds such a project. **Not done: the version number**, which waits for Andy's word |
| d | `run_tests.sh` called `./a.out` and checked nothing. | **done** (`dcdd97f` and before): it builds and runs `ctest` |
| e | The four notes with questions that the first authors left in `dephier.hpp`. | **left as they are**: they are the authors' own, and theirs to answer or remove |
| f | A raster build in double precision. | **done**: the same hierarchy as in single, on 29 maps |
| g | RichDEM from upstream (issue 5). | **done locally** (`42fa660`): the submodule is at upstream's `f75510f`. Upstream had changed `Array2D::iToxy`; the two calls here are gone. A fresh clone fetches it. Issue 5 can be closed once this is pushed. **Then moved to RichDEM `v3.0.0rc1`** (2026-12-29, below) |
| h | The cell lists (below). | **done** |
| i | From WTM's notes: a check that a network's cells are numbered by position. | **done** (`edd1bc0`): `NumberedNorthThenWest` |

### 2h. The cell lists: done (`0a3796da`)

Approved by Andy on 2026-12-28, as a method that gives a reproducible order while the hierarchy itself is not changed by it,
and open to callers such as WTM. `CellsInFillingOrder` in `include/dephier/filling_order.hpp`, which is an eighth header to
vendor:

    struct FillingOrder {
      std::vector<std::uint32_t> cell;       // every cell that is in a depression, once: leaf by leaf, each leaf from the lowest up
      std::vector<std::size_t>   first;      // leaf d's cells are cell[first[d]] up to, not including, cell[first[d+1]]
      std::vector<std::uint8_t>  new_level;  // 1 where a cell is higher than the one before it in its leaf, and at a leaf's first cell
    };
    FillingOrder CellsInFillingOrder(dem, label, deps);   // a raster
    FillingOrder CellsInFillingOrder(net, h);             // a network

- **Order:** within a leaf by elevation, the lowest first. Cells of one elevation are a group, and within a group the order is by
  position, north then west. It needs no flood: every cell of a leaf drains to the pit over cells no higher than itself, so the
  cells of a leaf below any water level are one pool.
- **Equal** means equal as numbers, which is the hierarchy's own test (0.0 and -0.0 are equal). No tolerance.
- **Every cell of the leaf is in its list**, the slopes above its sill too. Cells that drain to the ocean past every depression are
  in none.
- **Merged depressions have no list of their own.** Their cells are those of their leaves.
- **`NetworkDepression::my_cells` is gone.** It named some cells twice and was one array for each depression.
- **Checked:** against a sort of its own in `rules_check`, on 18,735 maps with 449,967 cells in depressions and 89,363 levels of
  several cells; three deliberately wrong versions fail the tests.
- **Cost:** 0.04 s on the Minneopa DEM beside 0.34 s for the hierarchy; 0.46 s beside 15.6 s on 12 million cells, and 65 MB there.

What it costs WTM: its code that reads `my_cells` (6 places) reads the new arrays, and its own sort and its tolerance of
1e-9 m can go.

## 3. Tests to add or run

| | test | state |
|---|---|---|
| a | **WTM on this code**: its own fixtures, with exits at the catchment boundary, and Fill-Spill-Merge. | not run; Andy's to start. See part 6 |
| b | The whole suite under the address and undefined-behavior sanitizers, GDAL programs and real MPI included. | **done**: 59 of 59, nothing reported |
| c | The thread sanitizer on the final code. | **done**: the test passes, and four maps with flats cut by seams, in up to 13 tiles, show no race |
| d | A map of 100 million cells on this machine: tiled against serial. | **done**: all match; and it found that the volumes were slow, now fixed. See below |
| e | More than one node, on Agate, at a size that serial cannot hold. | needs Andy's word |
| f | Real MPI in `ctest` on fixtures with ties. | **done**: five tests, in 2 to 5 processes |
| g | Continuous integration. | **written** (`.github/workflows/tests.yml`): with GDAL and MPI, and without GDAL. Not yet run: it acts once pushed |
| h | Another compiler. Only g++ 13.3 is installed here. | open; the CI runner's compiler will be a second |
| i | `dephier_paper_tests.exe`. | it runs to the end on the Corsica example and writes its four files. Whether its numbers are the manuscript's was not checked: the manuscript's inputs are not here |
| j | `rules_check` on 300,000 maps, as a script. | **done**: `tools/before_release.sh`. 59 of 59 tests, and 0 of 281,125 maps fail (the rest had no way out for their water and were refused) |

Also run on the final code, with RichDEM from upstream: the 377 comparisons of `once.sh` for stitch and for MPI, the 1,560
runs of `hard.py`, Minneopa at three roundings, and the 12-million-cell map as it is and rounded. All match serial, sill cells
and spill targets included. `ctest` is now 59 tests, in Release, with assertions on, and from a fresh clone.

**3d, the map of 100 million cells** (10,000 by 10,000, synthetic, rounded to 0.1 m; 5.7 million depressions). Both tiled
builds match serial in labels, flow directions, the tree with its sill cells and spill targets, and volumes (MPI in 10 tiles,
stitch in 3). But they took 28 and 39 minutes, where 12 million cells had taken about 25 s. The cause was in the serial
library, in the volumes: each cell climbed the tree a step at a time to the depression that holds it. Fixed (`355541e5`,
`HolderOfCell`):

| the serial build, in seconds | 6.25 million cells | 25 million | 100 million |
|---|---|---|---|
| flood | 2.1 | 13.6 | 66.9 |
| tree | 0.2 | 1.0 | 5.3 |
| volumes, before | 2.0 | 40.7 | 359.3 (with the first half of the fix) |
| volumes, now | 0.1 | 0.5 | 2.7 |

The flood itself still grows a little faster than the map (4 times the cells, 5 to 6 times the seconds), which is what memory
that no longer fits the processor's cache does. After the fix the MPI program on that map, in 10 tiles, both builds and the comparison together: 145 s where it had
taken 1,696 s, in 9.8 GB, and everything matches serial. So do the 377 comparisons of `once.sh` for stitch and for MPI,
the 1,560 runs of `hard.py`, Minneopa at three roundings, and the 12-million-cell map as it is and rounded.

## 4. Documents

| | task | state |
|---|---|---|
| a | `CHANGELOG.md` | **done**: added, changed, refused, fixed, and "Moving from 1.0" |
| b | `CITATION.cff` | **done**: the three authors and the article of 2020 (doi 10.5194/esurf-8-431-2020, checked at doi.org). No version in it yet |
| c | `README.md` re-led | **done**: what the repository computes now, then the manuscript as where it began |
| d | One page that states the rules | **done**: `RULES.md` |
| e | What is stale | `BENCHMARKS.md` was already reframed. `ENHANCEMENTS.md` has a note at its top on what the retired replay makes history. **Open, for Andy:** whether the handoffs and their reports move to `archive/` |
| f | A note for whoever moves from `v1.0` | **done**, in the changelog |

## 5. After this release: the distributed build as a library

What WTM would need before it could take a parallel depression hierarchy as a dependency, and none of it exists:

- an interface in `include/`, without the serial build and the comparison that the two programs carry;
- tiles of a **network** with **exits**: the tiled build takes a full raster with an ocean, and WTM's hierarchy is of a list of land
  cells with exits at the catchment boundary and outlets;
- cuts in both directions (now columns only), and a run on more than one node.

## 6. WTM

**WTM will use this repository directly, and not a copy of its headers** (Andy, 2026-12-28). What that needed here is in: another
project can take this one in with `add_subdirectory` and gets the headers alone, with its own RichDEM (task 2c, and a test of
it). The headers build against the RichDEM that WTM has now and against upstream's. The headers as of `355541e5`.

**RichDEM 3 (2026-12-29, at Andy's word).** The submodule is at upstream's `v3.0.0rc1` (`bf0ba12`), and the code here is
ported to it: lower-case header names, the new names of `Array2D`'s methods, `read_raster` and `write_raster` in place of
`Array2D`'s own reading and writing, `get_flat_mask` and `resolve_flats_flowdirs_barnes2014` in place of
`resolve_flats_barnes` and `d8_flow_flats`. The headers no longer build with RichDEM 2. Checked on the ported code:

| check | result |
|---|---|
| `ctest`, Release | 59 of 59 |
| `ctest`, Debug with the address and undefined-behavior sanitizers | 59 of 59 (the 8 MPI tests with the leak check off: the leaks reported are in `MPI_Init`, in the MPI library) |
| `ctest` with `-DUSE_GDAL=OFF` | 6 of 6 |
| `dephier.exe` before the port (RichDEM `f75510f`) and after, on 75 maps: the fixtures, Corsica, 24 random maps, 3 maps of plain relief, 10 hard grids, Minneopa at three roundings, and the two maps of 12 million cells | every file written is the same: the graph, the labels with their georeference and NoData value, the map and the table of what position decided. The printed text differs in times alone |
| `once.sh`, stitch and MPI against serial | 377 of 377 each |
| `hard.py` | 1,560 runs, all exit 0 |
| Minneopa at three roundings and the two maps of 12 million cells, in 8 tiles, stitch and MPI | all match serial, flow directions included |
| `tools/before_release.sh` | 0 of 281,125 maps fail |

The map of 100 million cells and the thread sanitizer were rerun on 2026-12-30, on the branch `water-vol-out` (part 1). Not measured: how far RichDEM 3's new
D8 rule changes the directions that the tiled programs give to flats. **What it costs WTM:** WTM builds these headers
with its own RichDEM, a RichDEM 2 (`4308687`), so its next step to these headers needs RichDEM 3 at the same time, and
with it RichDEM 3's Fill-Spill-Merge. RichDEM's own tests are kept out of this build (`set(WITH_TESTS OFF)`): left on, its
test joined `ctest` here without being built.

**Pull requests to RichDEM (2026-12-29, at Andy's word; from branches of the fork `awickert/richdem`, never pushed to
`r-barnes/richdem` itself).** Each was built on RichDEM's `master` (`a6f0a76`) and run through its unit tests.

| PR | what | shown by |
|---|---|---|
| r-barnes/richdem#111, **merged** 2026-12-29 (`2772692`) | `-0.0` has the key of `0.0` in RichDEM's radix heap | RichDEM's hierarchy differed on 7,516 of 20,000 small maps with `-0.0` in them, and on none after |
| r-barnes/richdem#112 | RichDEM's tests are built by default only when it is the top-level project | a parent project's `ctest` lists its own test alone |
| r-barnes/richdem#113 | the changelog names what became of `resolve_flats_barnes`, `d8_flow_flats` and `d8_flats_alter_dem` | changelog only |
| r-barnes/richdem#114 | a bad label is an exception that can be caught (it ended the program); NaN outside the ocean is refused (it was taken in silently) | a test for each, failing without its commit |
| r-barnes/richdem#115 | the depression that holds a cell is found by skipping up the tree | marginal volumes on 100 million cells: 528.3 s before, 2.7 s after, every depression's count and sum the same |

Not sent, because they are decisions and not repairs: RichDEM carries its own, older copy of the hierarchy with the same
names as this library (one file cannot include both); and a cell beside NoData drains into it before any lower neighbor.
Once #112 is in a RichDEM that this repository pins, `set(WITH_TESTS OFF)` in `CMakeLists.txt` can go.

**WTM's notes on this repository** are in `HANDOFF_WTM_REVIEW_2026-12-28.md`. Taken up: a check of the numbering
(`NumberedNorthThenWest`), one RichDEM for a parent project, and the order of a merged depression's cells stated in
`filling_order.hpp`. For version 2.0, and Andy's to decide: `water_vol` out of the record (issue 8; WTM is for it, and so is Barnes), and the
network's core split from the raster front end, so that a caller on a network needs no RichDEM at all. WTM asks for no split
of flats and no tolerance, and does not need the tiled build at its present sizes.

**WTM's run on this code is test 3a.** Its session proposes a trial on a branch of its own before the tag, not merged. Andy said
on 2026-12-28 that it sounds good; he tells WTM, since this session does not write to it. The headers to try are those of `355541e5` or later.

**The parallel build as a dependency** is part 5: a later release.

## 7. The release itself

**Done 2026-12-30:** `network-hierarchy` is on `master` by fast-forward, and pushed; CI passed on it (59 of 59, and 6 of 6
without GDAL). Each further step needs Andy's word in the message that asks for it: the
version in `CMakeLists.txt`, `CITATION.cff`, and `CHANGELOG.md`; the annotated tag; release notes, approved; push the tag; the GitHub
release, which is what a DOI is made from.
