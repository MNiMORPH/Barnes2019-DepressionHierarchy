# HANDOFF: a depression hierarchy on a network of cells, for the water table model as it is now

Written 2026-12-26 by the WTM coordinating session (Claude Opus 5.5) for a new session in this repository, at Andy
Wickert's request: "write a very detailed handoff for ... the depression hierarchy ... I will then spin up a Claude
session there and have it follow your handoff to build exactly what you need in the depression hierarchy to work
inside the water table model as it exists right now. Advise it as well on whether this should be an expansion of the
existing depression hierarchy or if this should be a new fork of it with different capabilities."

Read this whole file before writing code. Every claim about WTM below names its file and line at WTM commit `df566aea`
(github.com/awickert/WTM, branch `master` = local `fork-master`, checkout at `/home/awickert/models/WTM`). Verify each
against that checkout before relying on it; if one is wrong, say so in your report rather than working around it.

---

## 0. The answer to Andy's question first: expand this repository, do not fork it

**Build the network hierarchy here, in this repository (the MNiMORPH fork, `master`), as a new entry point beside
`GetDepressionHierarchy`, sharing its hierarchy assembly, its volume code, and its deterministic tie-break rules. Do
not make a separate fork with its own copy of the algorithm.** The reasons, in order of weight:

1. **One rule, one definition.** The defect that started this (section 2) is two copies of the hierarchy code that
   break ties differently: WTM's vendored copy sorts outlets on elevation alone; this repository's copy sorts on
   elevation, then the outlet cell, then the pit cells. This repository has already paid for duplication once: the
   outlet scan was triplicated, a NoData bug lived in all three copies, and the stitch and MPI tie-breaks drifted apart
   (ENHANCEMENTS.md, ENH-5; `tools/dh_outlets.hpp` header). A second fork would be a fourth copy.
2. **A raster is a special case of a network.** WTM's network hierarchy is written to give the raster hierarchy to the
   last bit when handed the network of a full raster (WTM `src/network_hierarchy.hpp:7-9`; test
   `src/test_network_hierarchy.cpp:130`, "a raster, as a network, has the raster's hierarchy"). So the network form is
   a generalization of what this repository does, not a different capability. The raster path can, in time, become a
   thin wrapper that builds the network of the raster and calls the network entry point.
3. **The distributed build can follow.** The tiled/MPI pipeline here (VALIDATION.md) floods tiles and stitches seams.
   A network entry point is the shape a distributed cell-list build would take later; keeping both in one repository
   keeps that path open. It is NOT part of this job (section 7).
4. **Upstream.** The serial-output-changing items already recorded for Richard Barnes (RICHARD_REVIEW_NOTES.md, items
   1 to 3) are the same kind of change this job adds one more of (section 4.2). One repository, one review list.

What stays WTM's and should NOT move here: the *meaning* of WTM's exits (how outflow is booked: coast, catchment
boundary, outlet), WTM's FillSpillMerge and its Depression fields for it (`water_vol`, `wtd_vol`, `wtd_only`,
`is_full`), and the extended FillSpillMerge (WTM's in-solve lake code). Here, an exit carries a level and an opaque
small integer tag that the caller interprets (section 3.1).

---

## 1. Context: what WTM is and why it needs this

WTM (github.com/awickert/WTM) is a groundwater and lake model, C++20 with PETSc and MPI. Its current default
(`model: integrated`) solves groundwater and lakes in one implicit solve; the lakes come from the depression
hierarchy. Andy's term for what the model does with the lakes in the solve is the **extended FillSpillMerge**
(`benchmark/EXTENDED_FSM_DESIGN.md` in WTM): routing separated from moving water, rates through time. Use his words;
never call it "the lake walk".

Since 2026-12-25 the integrated model runs on **a list of the study area's cells** (`parallel.layout: regions`), not
on the full raster: an irregular watershed with no-data outside, a closed outline, and outlets (mask value 2, a fixed
water level at the outlet's own ground). The raster hierarchy cannot describe that, so on 2026-12-25 WTM gained its own
hierarchy for any network of cells: `src/network_hierarchy.hpp` (268 lines, commit `2e736d31`, "A depression hierarchy
for any network of cells", WTM issue #23). It does the FLOOD (finding depressions, labels, receivers, and the links
where depressions meet) on a network, then hands the links to WTM's vendored copy of this repository's code for the
rest: `dh::BuildHierarchyFromOutlets` (vendored `src/dephier.hpp`) and `dh::CalculateTotalVolumes`.

The hierarchy is built once over the whole study area (WTM `src/WTM.cpp:903-910`, `build_lake_set`), then whole
"depression-hierarchy units" are given to MPI ranks by a partition tool. The ranks do not enter the hierarchy build.
Building it is cheap at present: on the Minneopa Creek watershed at 30 m (399,008 land cells), `hierarchy=0.503` s of a
`run=394.754` s run (Agate job 11217093, SOLVETIME line). Speed is not the reason for this job; determinism and one
source of truth are.

---

## 2. The defect that triggered this, measured

WTM's watershed tool and the model, on the Minneopa Creek DEM (30 m, true 1 m averages), route a 76-cell patch to
the outlet on some study-area boxes and to the coast on others, with identical ground. Traced (WTM report
`/tmp/claude-1000/-home-awickert-models-WTM/5cda2eec-2805-4e04-8db5-e1ddd57882d4/scratchpad/patch_flip_report.md`;
Agate jobs 11226953 and 11227076; tools merged in WTM as `benchmark/minneopa/patch_flip/`):

- A leaf depression (pit 298.643341 m, 10 cells) has one rim cell (ground 299.932281 m, float bits `4395f755`) with
  lower neighbors in two different drainages: toward the coast at 299.594818 m, toward the outlet at 299.762634 m.
- The flood records both links AT THE RIM CELL ITSELF, at its own ground (`src/network_hierarchy.hpp:214-217`: two
  depressions meet "at the higher of the two cells"). So the two links tie bit for bit, by construction: same
  `out_elev`, same `out_cell`.
- Which one wins: the links live in an `unordered_map` reserved to `3 * (pits + 1)` buckets
  (`network_hierarchy.hpp:161-162`), are copied out in iteration order (vendored `dephier.hpp:340-341`), sorted by
  `out_elev` alone with the unstable `std::sort` (`dephier.hpp:348-350`), and the first tied link visited wins; the
  second is skipped because both sets are already joined (`dephier.hpp:383-391`). The bucket count depends on how many
  pits the box holds, so the winner depends on the box's SIZE as well as its offset. The same ground cut with twelve
  different margins split 6 to 6.
- The census found this the only such tie in that watershed, but the same rule decides every full lake's spill inside
  the model (`geolink`, WTM `src/lake_network_from_hierarchy.hpp:63`), so the model's lake-to-lake routing at a tie is
  box-dependent too. It is deterministic within one run.
- Side finding: `OutletLink` (vendored `dephier.hpp:165-170`) does not order its two labels and its hash is not
  symmetric, so the table holds each meeting twice, once per orientation.

This repository already removed the order dependence in its own `include/dephier/dephier.hpp:670-684` (sort by
`out_elev`, then `out_cell`, then the min/max of the two depressions' pit cells) and in `tools/dh_outlets.hpp`
(per-pair reduction: lowest `out_elev`, tie by lower `out_cell`). But in the case above both links share `out_cell`,
so those keys fall through to the pit cells: deterministic and box-independent, but positional. It could send the
spill toward the higher side.

---

## 3. What to build

### 3.1 The input: a network of cells

Mirror WTM's `SurfaceNetwork` (`src/network_hierarchy.hpp:48-63`); keep the names unless this repository's naming
review (DH_API_NAMING_REVIEW.md) says otherwise, and if you rename, give WTM a table of old to new.

- cells `0 .. n-1`; per cell: `elevation` (float, m), `area` (double, m^2), `ocean` (uint8: 1 = an ocean cell, where
  flooding starts; a network may have none), `exit_kind` (uint8 tag, 0 = no exit; the hierarchy treats every nonzero
  tag alike and only passes it through), `exit_level` (float, m; read only where there is an exit);
- neighbors in compressed-sparse-row form: `first` (n + 1 entries), `neighbor`. The ORDER of a cell's neighbors
  decides between equals and nothing else. WTM's network builders (`src/network_of_cells.hpp`,
  `src/network_of_study_area.hpp`) list neighbors "in the order the raster code visits them" and number cells in the
  raster's row-major order, so that a full raster's network reproduces the raster hierarchy.
- An EXIT is where water leaves the network at a cell, once it stands above the exit's level. It acts as an ocean
  cell of that elevation beside the cell would: the sill is the higher of the level and the cell's ground
  (`network_hierarchy.hpp:32-39`).
- Refusals (copy `check_network`, `network_hierarchy.hpp:76-99`): arrays of the wrong length, a neighbor list that
  ends before it starts, a neighbor that does not exist, an asymmetric connection (a has b but b lacks a), more cells
  than a 32-bit cell number holds, and (in the build) no way out at all and any depression that finds no way out.

### 3.2 The output

Mirror WTM's `NetworkHierarchy` (`network_hierarchy.hpp:65-74`):

- `deps`: the `Depression` records, `deps[0]` the ocean (everything outside), with at least the fields WTM's
  integrated model reads: `pit_cell`, `out_cell`, `parent`, `odep`, `geolink`, `pit_elev`, `out_elev`, `lchild`,
  `rchild`, `ocean_parent`, `dep_label`, `cell_count`, `dep_area`, `dep_vol`, `my_cells` (checked by grep over WTM's
  `src/lake_network_from_hierarchy.hpp`, `lake_parts.hpp`, `lake_network.hpp`, `lake_path.hpp`, `WTM.cpp`,
  `network_*.hpp`; note those first files are being renamed in WTM right now: `lake_network.hpp` ->
  `extended_fsm.hpp`, `lake_path.hpp` -> `extended_fsm_one_lake.hpp`, `lake_parts.hpp` -> `extended_fsm_parts.hpp`).
  `ocean_linked`, `water_vol`, `wtd_vol`, `wtd_only` and `is_full` are not read by the integrated model.
  **`dep_area` and area-weighted `dep_vol` are required**: this repository's `Depression` has no `dep_area` and
  computes `dep_vol = cell_count*out_elev - total_elevation` with unit area (ENH-4-area-weighted-volumes.md, parked
  2026-07-28). The network entry point must weight by `area` exactly as WTM does
  (`network_hierarchy.hpp:253-264`: each cell goes to the smallest depression that floods it and adds
  `(out_elev - z) * area` there; then `CalculateTotalVolumes`). This is the moment to un-park ENH-4 for the network
  path; do the raster path too only if it is cheap and bit-identical where all areas are 1.
- `label` (per cell: its leaf depression, or OCEAN), `final_label` (per cell: the smallest depression that floods
  it, or OCEAN), `receiver` (per cell: the cell its water runs to; `NO_RECEIVER` for a pit or the ocean,
  `DRAINS_OUT = NO_RECEIVER - 1` for a cell that drains out by its exit).
- Per cell, `cell_leaves_by`: the exit tag by which what runs off the cell leaves (0 where it ends in a depression;
  an ocean cell counts as the coast tag the caller names). Per depression, `spill_leaves_by`: the tag by which its
  spill leaves, for depressions whose spill goes to the outside (`network_hierarchy.hpp:232-251`). WTM needs these to
  book outflow to the sea apart from outflow over its boundary.

### 3.3 The algorithm

Port WTM's `hierarchy_of_network` (`network_hierarchy.hpp:101-266`) step for step, then change only what section 4
says. In particular keep:

- Seeds: ocean cells that border land, then pits, each in cell order; then the exits, ADDED LAST, each as
  `n + cell` at its level. The queue (`radix_heap::pair_radix_heap`) gives the lowest key first and, of equal keys,
  the one added last, so an exit at the level of a flat is taken before the flat's pits and the flat drains by it
  rather than becoming a depression of no depth (`network_hierarchy.hpp:118-123`; test
  `test_network_hierarchy.cpp:327`). **Warning:** this repository's `radix_heap.hpp` change #2 (RICHARD_REVIEW_NOTES,
  "equal-elevation items ... now each minimum-key bucket is sorted by value (cell index)") would put exits (`n + c`,
  larger than every cell) LAST among equals and break this. Whatever order you choose for equal keys must keep exits
  ahead of cells at the same level, and must be shown by the flat-exit test.
- A cell is labeled by the first neighbor that reaches it and drains to it; a cell of a flat taken twice is listed
  twice in `my_cells`, as the raster hierarchy lists it (WTM drops the second).
- An exit popped at a cell already labeled is a meeting between OCEAN and that cell's depression at
  `max(z[c], level)`.
- Two depressions meet at the higher of the two cells (`network_hierarchy.hpp:214-218`).
- After `BuildHierarchyFromOutlets`: refuse any depression without an `out_cell`, with WTM's message
  (`network_hierarchy.hpp:224-230`), then `spill_leaves_by`, then volumes.

---

## 4. The determinism to add

### 4.1 Per pair of depressions: keep one link by a total order

In the flood's `meet()`, each candidate link between depressions A and B has a sill cell (the higher of the two
cells that touch, or the exit's cell) at `out_elev`, and a LOWER side: the other cell's ground (for an exit, the exit's
level when the cell's ground is the sill, else the cell's ground). Record `below_elev` (and `below_cell`) with the
link. Key the table by the UNORDERED pair (min, max of the two labels), so each meeting is held once. For each pair
keep the candidate smallest in `(out_elev, below_elev, out_cell, below_cell)`.

### 4.2 Across pairs: sort by a total order with the physical key second

Sort all links by `(out_elev, below_elev, out_cell, then this repository's pit-cell keys: min and max of the two
depressions' pit_cell)`. The second key is the new rule. Andy, 2026-12-26: "I like the idea of going to the lower
ground beyond the sill as a way of breaking ties deterministically." It is the rule WTM already uses for where a spill
to the outside leaves (`spill_leaves_by`, `network_hierarchy.hpp:236-250`: the lowest way on from the sill), now
applied between depressions. On the Minneopa case it picks the coast side (299.594818 m below the sill against
299.762634 m) on every box.

Two choices inside this, to state as proposals in your report and in RICHARD_REVIEW_NOTES.md: (a) the lower side is
compared by ELEVATION, not by slope (a diagonal neighbor is 1.414 times farther; elevation matches what
`spill_leaves_by` does); (b) the keys after `below_elev` are positional (cell numbers in row-major order). Row-major
order between two cells does not change when the box is shifted or widened, as long as both are inside it, so these
keys are box-independent; the hash-table order was not.

### 4.3 The same rule in the raster path and the distributed tools

`GetDepressionHierarchy`'s outlet sort (`include/dephier/dephier.hpp:677-684`) and the per-pair reduction in
`tools/dh_outlets.hpp` must get the same `below_elev` key, or the raster, stitched and MPI builds will part from the
network build at ties. One comparator, defined once, used by all (this is ENH-5's lesson). The distributed build's
bit-identity to serial (VALIDATION.md) must still hold after the change: rerun its CTest cases.

This changes serial output at exact ties (like items 1 to 3 of RICHARD_REVIEW_NOTES.md). Add it there as item 4 with
the Minneopa case as its motivation.

---

## 5. Tests (each new one shown to FAIL without the change, then pass; say how you showed it)

Andy's rule: a regression test must be shown to bite. Revert the fix cleanly, confirm the test fails, restore, and
check with `git diff` that only the intended lines changed.

1. **The raster as a network has the raster's hierarchy** (port `test_network_hierarchy.cpp:130`): the network of a
   full raster with its ocean cells gives `GetDepressionHierarchy`'s tree to the last bit (this repository's canonical
   signature, `tools/dh_canonical.hpp`, plus labels and volumes with all areas 1).
2. **Port WTM's network cases** (`test_network_hierarchy.cpp:164-337`): exits in place of ocean cells drain the land
   as before; an outline with a hole and a one-cell neck, the hole a wall; the same with the hole an exit at 3.5 m; an
   outline that is a catchment boundary with one place of coast; two lakes side by side, one spilling over the boundary
   and one to the coast; a flat that reaches an exit at its own level drains by it; what is refused.
3. **Area-weighted volumes**: a fixture with unequal areas where the unit-area volume is wrong by a known amount.
4. **The tie by lower ground**: a small hand-made network (a few dozen cells) in which one depression's single rim
   cell has lower neighbors in two drainages that leave by different exits, the two lower grounds different. Assert
   the spill goes to the lower side.
5. **Translation and size invariance** (the test that would have caught the defect): embed the same terrain in boxes
   with several different margins on each side (at least the 12 combinations the WTM census used: margins 20 to 100
   cells), build each, and assert that every cell's fate (the exit tag it leaves by, and its depression's parent
   chain mapped back to the terrain's own coordinates) is the same on all boxes. It must fail on WTM's current code
   (the vendored sort plus the hash table), which you can reproduce here by building with the old comparator.
6. **Everything this repository already runs** (`run_tests.sh`, the CTest suite including the `mpi_*` and `stitch_*`
   cases) still passes, with any change explained.

The real Minneopa case can serve as an extra check: the WTM coordinator can supply the cut DEM and mask (Agate
`/projects/standard/awickert/awickert/claude-wtm/patchflip/` and the `*_mod` folders under `.../dem_watershed/`), and
`benchmark/minneopa/patch_flip/patch_hierarchy.cpp` in WTM shows how the patch was inspected. Ask for them; do not
copy from Agate yourself unless Andy says so.

---

## 6. What WTM will do with it (not your job; so that you build to it)

The WTM session will replace `src/network_hierarchy.hpp`'s body and the vendored `src/dephier.hpp` with this
repository's header (vendored at a pinned commit, or as a submodule: Andy decides), keeping WTM's exit meanings in a
thin adapter, and then check: WTM's `test_network_hierarchy` and `test_cell_list` (including the map-against-list case
at `test_cell_list.cpp:367-377`), the Minneopa hierarchy before and after (every difference must be an exact tie,
counted), and WTM's suites. Any WTM test reference that contains a tie may move; that is expected and will be
reported, not hidden. So:

- keep it header-only, C++20, no new dependencies, no GDAL in the network path;
- keep `Depression` able to carry WTM's extra fields (WTM's `model: separate` FillSpillMerge needs `water_vol`,
  `wtd_vol`, `wtd_only`, `is_full`): either add them, or make the record extensible; say which, with the reason;
- name every public function and type in one place and give WTM the list.

---

## 7. Not part of this job

- A distributed (MPI) build of the network hierarchy. Not needed now (0.5 s at Minneopa). It becomes a question when
  Australia at 15 arc-seconds (an estimated 40 million land cells, not measured) is set up, and WTM will measure the
  serial build's time and memory there first. Design notes welcome; no code.
- Changing WTM. Changing WTM's FillSpillMerge or extended FillSpillMerge.
- Treating an exact tie as a split between two parents. The hierarchy is a binary tree with one parent and one
  `geolink`; a split would mean redesigning WTM's lake network. The WTM trace advised against it.

---

## 8. How to work (Andy's standing rules; the global ~/.claude/CLAUDE.md applies and wins over this list)

- Granular local commits, one logical change each, message saying what and why; never squash or rebase; never
  `git checkout -- <file>` on uncommitted work. Commit trailer as your session gives it.
- Never push, tag, release or open a pull request (to MNiMORPH or to r-barnes) without Andy's explicit word in the
  current message.
- Any threshold, default or ordering you choose is a proposal: one sentence in the report, Andy decides.
- Numbers in your report are pasted from output. American English, no em-dashes.
- The laptop is for editing and small tests; heavy runs go to Agate only with Andy's word.
- Keep a report file with IN PROGRESS / COMPLETE at its top, appended as you go, so a lost session costs minutes.
- End your report with what now exists, what it does, the tests that show it, and what is left for WTM.

---

## 9. Where things are

| what | where |
|---|---|
| WTM checkout | `/home/awickert/models/WTM`, branch `fork-master`, commit `df566aea` or later |
| WTM's network hierarchy | `src/network_hierarchy.hpp` (to be replaced by yours) |
| WTM's vendored hierarchy | `src/dephier.hpp` (Depression record at :90-155; outlet sort :348-350; outlet visits :375-395) |
| WTM's network builders | `src/network_of_cells.hpp`, `src/network_of_study_area.hpp` |
| WTM's tests of it | `src/test_network_hierarchy.cpp`, `src/test_cell_list.cpp` |
| WTM's plan for converging the two codes | `benchmark/DH_INTEGRATION_PLAN.md` (written for the raster swap; the network entry point supersedes much of it) |
| The tie trace | WTM `benchmark/minneopa/patch_flip/`; report path in section 2 |
| This repository's tie rules | `include/dephier/dephier.hpp:670-684`, `tools/dh_outlets.hpp`, RICHARD_REVIEW_NOTES.md items 1-3 |
| Area-weighted volumes plan | `ENH-4-area-weighted-volumes.md` |
