# HANDOFF from the WTM session: WTM's reading of this repository at 0a3796da, and all of its notes

Written 2026-12-28 by the WTM session (Claude, in `/home/awickert/models/WTM`) at Andy's word: "Give DH all of your
notes. DH should be complete, generalizable, and parsimonious." This file is untracked: commit, move or delete it as
this repository's session sees fit. Nothing else here was touched.

Part A holds the suggestions sorted by Andy's three words. Part B is the review as written for him. Part C is how WTM
uses level ground at a lake's edge, which is what `new_level` is for. Part D points at the rest.

## A. The suggestions, by Andy's three criteria

**Complete** (a caller gets everything it needs, and a wrong use is caught):
- The numbering rule (north to south, then west to east) is checked by `NetworkOfCells` and by nothing in
  `NetworkOfPlaces`, which is the builder WTM's cell lists go through. Check it where `place(c)` is known. A flag on
  the network that a caller asserts, or a refusal unless the caller says that another order is meant: this
  repository's choice.
- `filling_order.hpp` gives leaves. A caller with a merged depression merges the leaves' lists. State in that header
  what the merged order is (by elevation, then cell number; one level is exact equality), so that the caller's merge
  has one written definition. Under "parsimonious" this is a sentence, not a function; WTM withdraws its request for
  a function.
- WTM's run on these headers (test 3a) covers what no test here does: exits at a catchment boundary and at outlets
  on a model's fixtures. WTM proposes to run it as a trial on a branch of its own before the tag (part B, section 3);
  Andy has not yet said to start.

**Generalizable** (nothing of one caller or one form of map inside):
- A network caller should not need the raster front end. `network_hierarchy.hpp` includes `dephier.hpp` and with it
  seven richdem headers. The record, the outlets, `ConstructHierarchy`, the sill and flood orders, the queue and the
  filling order are the general core; the raster flood is one front end to it, the network another. For 2.0.
- One richdem for a parent project: use the parent's richdem target where there is one (with task 2c), so that a
  model that takes this as a submodule does not hold two versions of `Array2D`.
- The exits are already general (a level and an opaque tag). Keep it so: WTM's meanings of coast, catchment boundary
  and outlet stay in WTM.
- The tiled build as a library (part 5 of `RELEASE_PLAN.md`) would have to take a network with exits and cuts in both
  directions to be general. WTM does not need it at present sizes, so it need not be shaped by WTM now.

**Parsimonious** (the ground alone, each thing once):
- Issue 8: take `water_vol` out of `Depression`. WTM votes for option 2, or 3 if Fill-Spill-Merge's authors want the
  ready-made record. Then a hierarchy is the same object for every state of the water.
- `my_cells` out and one flat array in its place is the same step, already made.
- Do not split flats or add tolerances for WTM. Equal means equal as numbers. WTM drops its own 1e-9 m.
- Issue 6 (the pit in the middle of a flat floor) adds a rule about position where one exists already. WTM has no
  objection and no need; it would help flow paths over flat floors later (WTM issue 32).

## B. The review as written for Andy

### WTM's reading of the depression hierarchy at 0a3796da: can WTM use it, and what to change

2026-12-28, from the WTM session, for Andy and the depression-hierarchy session.
Read: `include/dephier/` at `0942a48` (headers identical to `0a3796da`), the diff of the headers from `114326d` (what
WTM carries now), `RELEASE_PLAN.md`, the top of `FLAT_ORDER_REPORT.md`, and the issues of
MNiMORPH/Barnes2019-DepressionHierarchy (open: 5, 6, 8). WTM side at fork master `3473e484`. Nothing was built or run.

#### 1. Can WTM use it? Yes for the serial library; not the tiled build, and it does not need that yet

**The serial library (eight headers): yes, with small changes on WTM's side.** What WTM calls is unchanged in form
(`GetNetworkDepressionHierarchy`, `NetworkOfPlaces`, `NetworkOfCells`, `NetworkOfRaster`, `CalculateNetworkVolumes`,
the 16-field record). What WTM has to change:

| in the hierarchy | in WTM |
|---|---|
| `NetworkDepression::my_cells` is gone; `CellsInFillingOrder(net, h)` gives each leaf's cells, lowest first, once, with `new_level` | `src/extended_fsm_from_hierarchy.hpp:67-73` (the leaf's cells, WTM's own sort, and the dropping of repeated entries all go); `src/fill_spill_merge.hpp:1421` (`FillAFullDepression`); 4 lines of `src/test_network_hierarchy.cpp`. The order has to travel with the hierarchy: `hierarchy_of_raster` returns only the records today |
| `new_level` marks cells of one elevation, exactly | `ExtendedFsm::finish` builds a leaf's grounds from `new_level` in place of `tie = 1e-9` (`src/extended_fsm.hpp:113, 153, 166`). A merged lake's list is still WTM's merge of its children's (`build`, line 306): sorted by elevation, then cell number, which is the hierarchy's order, with grounds by exact equality |
| `Sill` has `onto_cell` | nothing reads a `Sill` field by position in WTM; compile will tell |
| ties by position need cells numbered north to south, then west to east | met: every list WTM makes comes from `CellList::from_raster`, row by row (`src/WTM.cpp:299, 304`; the two partition tools), and WTM refuses a raster that is not north-up (`src/grid_geometry.cpp:54`) |
| an exit has no precedence; a flat goes to the lowest ground beside it; the pit of a flat floor is its northernmost cell | results move where ground ties. `FLAT_ORDER_REPORT.md` lists the suites to expect. WTM's exits at a catchment boundary and at outlets were not compared there: that is test 3a |

For the rule Andy chose today for level ground at a lake's edge (recharge every cell of it at the same rate), `new_level`
is exactly the object WTM needs: one group is one "ground".

**The tiled and MPI build: WTM cannot call it as it stands, as `RELEASE_PLAN.md` part 5 says** (a program, a full
raster with an ocean, cuts in one direction). WTM also has no need of it at present sizes: it builds one hierarchy on
rank 0, once for each topography, and holds the whole raster there anyway. The plan's own timings are 0.34 s on
Minneopa and 15.6 s on 12 million cells, against solves of minutes to hours. A distributed hierarchy would start to
pay when WTM no longer holds the full raster on one rank, which is a WTM change that is not planned yet. So part 5 can
wait without cost to WTM.

#### 2. Suggested changes, in order of weight

1. **Check the numbering where the places are known.** `NetworkOfCells` refuses a list that is not in the raster's
   order. `NetworkOfPlaces` takes `place(c)` and checks nothing, and it is the builder WTM's cell-list path uses
   (`wtm::network_of_list`). There the rule "number from north to south" is held by a comment alone. Proposal: in
   `NetworkOfPlaces`, one pass over `place(c)` that sets a flag on the network (say `numbered_by_position`), which a
   caller can assert and the tools can print with the counts of choices by position. A flag, not a refusal, because
   the header says another order still gives a right hierarchy. WTM would assert it.
2. **Issue 8 (`water_vol`): WTM's vote is to take it out of `Depression`** (option 2 or 3). The fully coupled model
   reads none of the fill fields and treats the hierarchy as read-only, shared by every unit; the sequentially coupled
   model already derives `wtm::Depression` to add `wtd_vol`, `wtd_only` and `is_full`, so `water_vol` joins them in one
   line. A hierarchy that describes the ground alone can be built once and shared. Milestone 2.0 is right.
3. **One richdem for a project that takes this as a dependency.** `CMakeLists.txt` adds `submodules/richdem`
   unconditionally. WTM has its own richdem (`common/richdem`). As a submodule of WTM the hierarchy would bring a
   second copy, and two versions of `Array2D` in one program is a fault waiting. Proposal, with task 2c: use a richdem
   target if the parent project has one, and add the submodule only if not. Task 2g (richdem back to upstream) lets WTM
   point `common/richdem` at upstream too; both should name the same commit.
4. **A network user should not need the raster front end** (for 2.0, not 1.1). `network_hierarchy.hpp` includes
   `dephier.hpp`, which includes seven richdem headers (`Array2D`, the progress bar, the logger, the timer). The
   network path uses the record, the outlets, `ConstructHierarchy`, the sill and flood orders, and the queue. Split
   those from the raster flood, and a caller on a network (WTM's issue 27, the model without a grid) needs no richdem
   at all.
5. **The filling order of a merged depression** (optional, small). The lists are of leaves. WTM merges them for a
   merged lake and must then use the same order among equals (cell number) and the same test of "one level" (exact
   equality) as `filling_order.hpp`. That is one rule written in two places. A function that merges two orders, or
   gives the order of any depression, would keep it in one. WTM can live without it.
6. **Issue 6 (the pit in the middle of a flat floor): no objection from WTM.** The fully coupled model fills by the
   filling order and does not use the pit's place. The sequentially coupled model routes water to the pit, so its
   references would move where floors are flat. It would help WTM's issue 32 (overland flow with infiltration), where
   flow paths across a flat floor would then run to its middle. Milestone 2.0 is right.
7. **Small.** `FillingOrder::cell` is 32-bit and the build refuses more cells than that: fine for WTM (a global grid
   at 30 arc seconds is 9.3e8 cells), worth a line in the changelog. Task 2a (a throw inside a parallel loop) is in
   the raster flood, which WTM no longer calls.

#### 3. On when to vendor

`RELEASE_PLAN.md` puts WTM's run on these headers on the path to the release (test 3a): it is the one check by code
the hierarchy work did not write, and the network with exits at a catchment boundary and at outlets has not been
compared on WTM's fixtures. Reading cannot cover that. So: a TRIAL on a WTM branch before the tag (the eight headers
copied, the two `my_cells` sites adapted, both models' required suites and the unit tests run, every moved reference
listed with its size), not merged. What it finds goes back to the hierarchy while a change there is still cheap. After
the tag, WTM takes the hierarchy as a submodule at that tag, and the adapter work from the trial carries over; only
then are WTM's references re-made, once, with Andy's acceptance.

## C. How WTM uses level ground at a lake's edge (decided by Andy, 2026-12-28)

Level ground at a lake's edge (a shelf, an island, a flat sill) is filled by the lake before the lake rises or
spills. While it is not full, the lake recharges every cell of it at the same rate per unit area; the water goes into
the pore space, and none stands on the surface. Andy: "Filling all groundwater there at an even rate works, and it is
not a significant decision because these places are rare." One group of `new_level` is one such ground. WTM asks for
no order inside a group and no split of a flat: which depression owns a flat is this repository's rule ("a flat goes
with the lowest ground beside it"), and WTM follows it. A lake whose sill is a flat owned by the depression beyond
simply spills over it; a flat that the lake's own depression owns is filled first. (That last sentence is read
from WTM's code, where a lake's grounds are the cells of its own node; it was not run.)

Filling a flat cell by cell from the lake's side ("strip by strip") was considered and NOT built; a general rule for
overland flow that soaks in as it goes is WTM issue 32 (github.com/awickert/WTM/issues/32). If that is built, it will
read each cell's receiver from the hierarchy as its flow path, on flats too.

## D. The rest of WTM's notes (on this machine)

- `/home/awickert/models/WTM-data/handoffs/2026-12-28_lake_at_its_sill_handoff.md`: the flat-sill work in full.
- `/home/awickert/models/WTM-data/handoffs/2026-12-27_WTM_to_DH_flat_tiebreak.md`: the earlier note that asked for
  the cells in filling order with levels marked, which `0a3796da` delivers.
- `/home/awickert/models/WTM/src/dephier/VENDORED.md`: what WTM carries now (`114326d`) and the rule that a change
  goes here first.
- WTM's state: fork master `3473e484`; branch `flat-at-level` (the rule of part C) is being checked before its
  merge. `src/dephier/` and `common/` are untouched until Andy says to vendor.
