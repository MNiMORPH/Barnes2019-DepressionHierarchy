# HANDOFF: the order of equal-elevation cells, so a flat does not make leaves that hold nothing

Written 2026-12-26 by the WTM coordinating session for the session in this repository that built the network hierarchy
(NETWORK_HIERARCHY_REPORT.md). Andy Wickert asked for it after WTM vendored this repository at 897297e (branch
`network-hierarchy`) and found one difference that is not a tie broken another way. Read this, then
NETWORK_HIERARCHY_REPORT.md, then `include/dephier/radix_heap.hpp` before changing anything. Verify every WTM claim below
against the files named; if one is wrong, say so.

## What WTM found

WTM's branch `vendor-dh` (worktree `/home/awickert/models/WTM/.claude/worktrees/agent-aadc5212e152ec710`, head 7a4b1cab;
report `/tmp/claude-1000/-home-awickert-models-WTM/5cda2eec-2805-4e04-8db5-e1ddd57882d4/scratchpad/vendor_dh_report.md`)
builds every hierarchy from an unedited copy of 897297e. On real ground everything it changed is an exact tie:

- Minneopa Creek DEM watershed (411,856 cells): 154 of 9,858 depressions differ from WTM's old code, 101 sill ties,
  52 flat, 1 that follows; the way water leaves differs on 0 cells (Agate job 11248697, checked by brute force on the
  ground with `vdh_ties.py` in that scratchpad).
- The watershed is now the same on all 12 census boxes (job 11247318), where the old code split 6 and 6.

**But the leaf count went up:** the DEM 6,616 leaves to 6,618, the 30 m basin 4,206 to 4,207. The new leaves are
**leaves that hold nothing**: a pit cell on a flat becomes a depression of its own, at its own ground, where WTM's old
code had a neighboring depression claim it. From the report: "FLAT LEAF in new: leaf 4770, 22 cells, at 303.794067
(base: pit cell claimed by a neighbor at 303.794067); leaf 4775, 5 cells, at 303.806854 (same)"; one cell (295870)
gets a full level equal to its own ground, which the old code gave none.

On WTM's synthetic test fixtures, which are built on exact flats, this moves answers a lot (job 11249473, 87 fixture
rasters, 41 build another hierarchy): the golden references miss by 2.5e-02 to 1.4e+01 m; the in-solve golden by 0.8
to 1.7 m; `lake_in_solve_sills` finds 3 leaves and 2 merged on its nested basin, where it asserts 2 and 1. WTM has held
the merge rather than regenerate references around depressions of no depth.

## The cause

`include/dephier/radix_heap.hpp`, `pull()` (lines ~371-403 at 897297e): when bucket 0 is refilled with every item at
the minimum key, it is sorted by value, and `pop()` takes `back()`, so equal-elevation cells come out in DESCENDING
cell number. RICHARD_REVIEW_NOTES.md item 2 introduced this so that a tiled build reproduces the serial build over
flats. WTM's old heap took the LAST ONE ADDED among equals (LIFO). On a flat that holds a pit seed and the advancing
flood front, LIFO lets the front spread across the flat and reach the pit seed before it is popped, so the pit is
claimed by the depression that reached it; ordering by cell number pops a seed whose number is higher than the
front's cells before the front gets there, so it is labeled a new depression with no depth, and the front then meets
it at the same level. (That is the mechanism as WTM's agent read it; confirm it on the two DEM cells above, or on a
hand-made flat, before fixing.)

## What to build

A total order among equal keys that is (1) deterministic and the same in every box and in every tile split, as now,
and (2) lets a spreading flood claim the cells of a flat before an untouched seed on that flat starts a depression.
WTM's agent proposed: **among tied cells, take those the flood has already reached (pushed by a neighbor) before
untouched seeds (pits pushed at the start), by cell number within each group**. Consider whether that is enough, or
whether the right statement is about the flood front rather than the push origin (a seed pit should never become a leaf
when a neighbor at the same level already carries a label). Keep **exits ahead of cells at the same level** (exits are
pushed as `n + cell`; today they pop first because they are the largest numbers; the flat-exit test shows it), and the
ocean seeds' role unchanged.

Cost: the current per-bucket sort was measured (RICHARD_REVIEW_NOTES, item 2's perf note: about 3 % on rough terrain,
14 % on flat-heavy, 22 % on a pathological flat); keep the new order within that, or measure and say.

## What it must keep, and the tests

1. **No leaf that holds nothing on a flat that a neighbor reaches at its own level.** A new case: a hand-made flat with a
   pit seed whose cell number is above the front's cells, asserting it is claimed, not a leaf. Shown to fail on 897297e.
2. **Box invariance:** the 12-box test passes as now (0 cells differ).
3. **Tiled and MPI against serial:** 146 of 146 with the flat-partition replay, every fixture and split, and the random
   whole-number grids 60 of 60. This is the hard part: the flat replay (`DH_FLAT_PARTITION_REPLAY`, `tools/dh_flats.hpp`,
   `flat_partition_replay_proof`) reproduces serial's flat labelling, so a new serial order needs the replay to follow.
   If the new order cannot be reproduced across tiles, stop and report before changing the replay's guarantees.
4. **WTM's fixtures:** with the new order, the vendored copy should give WTM's old hierarchy on the synthetic flats
   wherever the old one was not itself a tie broken by position. WTM's session will measure that by re-vendoring
   (`dh_dump.x`, `raster_dump.x`, `vdh_ties.py`, the fixture census job script `vdh_fixtures.sbatch` in the scratchpad
   above); you need not run WTM, but say which of its cases you expect to return.
5. Everything `ctest` runs, in release and with assertions on, and the sanitizers as before.

Each new test shown to fail without what it tests (revert, run, restore, `git diff` to confirm only the intended lines).

## How to work

Andy's standing rules (the global ~/.claude/CLAUDE.md) apply. In short: granular local commits on `network-hierarchy`;
never push, tag or open a pull request without Andy's word; any order or threshold you choose is a proposal, stated in
one sentence; numbers pasted from output; American English, no em-dashes; a report file with IN PROGRESS / COMPLETE at
the top, appended as you go. Add the change to RICHARD_REVIEW_NOTES.md (it changes serial output on flats, like items
1 to 4), and update NETWORK_HIERARCHY_REPORT.md. End with the commit to re-vendor, so WTM can pin it.
