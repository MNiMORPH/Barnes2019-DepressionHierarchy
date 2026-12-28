# Changelog

## Unreleased: to be version 1.1

Code written for version 1.0 compiles as it is: the call is the same (`GetDepressionHierarchy(dem, label, flowdirs)`) and a
depression's record has the same fields. **What comes back differs wherever the ground ties**, and some input is now refused.
See "Moving from 1.0" below.

### Added

- **The depression hierarchy of any network of cells** (`network_hierarchy.hpp`, `network_of_cells.hpp`): each cell's elevation,
  area, and neighbors, and exits where water leaves. No ocean cells and no full grid are needed. Volumes are weighted by area.
- **One set of rules for ties**, the same in every build (`RULES.md`): the lowest ground beside; a flat is one place; an exit is
  ground at its own level; and last, by position, the northernmost and then the westernmost.
- **Where position decided, counted and mapped**: `dephier.exe` and `dephier_ties.exe` write `<prefix>-by-position.tif` and
  `<prefix>-by-position-sills.csv`; `ConstructHierarchy` can return the choices between sills.
- **`CellsInFillingOrder`** (`filling_order.hpp`): each leaf depression's cells in the order in which water covers them, with levels
  of equal elevation marked. For rasters and networks.
- **A tiled build and an MPI build** that give the serial hierarchy however the map is cut, as two programs
  (`dephier_stitch.exe`, `dephier_mpi.exe`) that check themselves against serial. Each tile holds its own columns and one on
  each side. They are programs, and not yet a library that another program can call.
- **The parts of the build as functions**: `FloodAndAssignDepressions`, `ConstructHierarchy`, the volumes. `ConstructHierarchy`
  takes any record derived from `Depression`.
- `tools/rules_check.py`: the hierarchy held to its rules by code that shares none with the library.
- Another project can take this one in with `add_subdirectory` for its headers, with a RichDEM of its own.

### Changed

- **Ties are not settled as in 1.0**, which took whichever cell its sweep reached first. On ground without ties nothing changes.
- **No depression is without depth.** Level ground that drains to lower ground beside it, or to the ocean at its own level, is
  no longer a depression of its own.
- **The pit of a flat floor is its northernmost cell**, and of those the westernmost.
- `Outlet` holds a `Sill` (the level, the ground beyond, the rim cell, the cell beyond) and has a direction. Only code that
  calls the parts of the build sees it.
- RichDEM comes from upstream again (`r-barnes/richdem` at `f75510f`).
- The elevation type is tested in single and in double precision.

### Faster

- **The volumes on large maps.** Each cell climbed the tree a step at a time to the depression that holds it. On 100 million
  cells that took 359 s beside 67 s for the flood; it takes 2.7 s (`HolderOfCell`).

### Refused now

- **Ground that is not a number (NaN).** It had no place in the order of the flood, and could take real land into a depression
  with no volume. A raster whose NoData is NaN is read with its NoData as ocean, as any other NoData is.
- **Rasters that are not north-up** (rows from the south, columns from the east, or rotated), by the programs. Ties go by
  position, and would go by another. The refusal prints the `gdalwarp` command that writes a north-up copy of the same cells.
- A network whose cells are listed out of the raster's order, by `NetworkOfCells`.

### Fixed

- A flat with cells at 0.0 and at -0.0 made a depression without depth.
- A label that is not allowed ended the program, in a build with OpenMP, where it should be an error that the caller can catch.
- The comparison of a tiled build with serial stopped with a crash on deep hierarchies (12 million cells).

### Moving from 1.0

- Nothing in calling code has to change.
- Expect other results where elevations tie: which depression owns level ground, where the pit of a flat floor is, and the
  tree at sills of equal elevation. Rounded or integer elevations have many ties; `dephier_ties.exe` counts them.
- Give the programs north-up rasters. Number a network's cells from north to south, and each row from west to east.
- Cell numbers are 32-bit: a map or network can have about 4.29 billion cells, and more is refused.

### Known

- A record still holds `water_vol`, which a model writes into; whether it should is issue 8, for version 2.0.
- The tiled build cuts a map into columns, and takes a full raster with an ocean, not a network with exits.
