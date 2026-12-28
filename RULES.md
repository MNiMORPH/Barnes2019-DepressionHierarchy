# The rules of the depression hierarchy

What decides which depression a cell belongs to, and where a full depression spills. Every build here follows them (raster,
network, tiled, MPI), and `tools/rules_check.py` holds the library to them with code that shares none with it. They are
defined in `include/dephier/flood_order.hpp` and `include/dephier/sill.hpp`.

## Three rules from the ground

1. **Water goes to the lowest ground beside it.** A cell drains to its lowest neighbor. A full depression spills over its lowest
   sill, and of sills at one elevation, over the one with the lowest ground beyond it.
2. **A flat is one place.** A flat is a connected set of cells of one elevation, none with lower ground beside it. It goes whole
   to one depression: the one that reaches it from the lowest ground beside it. Where water crosses a flat as a rim, the
   ground beyond is the lowest ground beside that flat, however wide it is. A flat that nothing lower touches is the floor of
   a depression. No depression is without depth.
3. **An exit is ground at its own level.** Where water leaves a network (`network_hierarchy.hpp`), the exit acts as an ocean cell
   of its level would, with no precedence: a flat with lower ground beside it goes there, and not out by an exit at its own
   level.

Elevations are compared as numbers, with no tolerance. 0.0 and -0.0 are equal. An elevation that is not a number is refused.

## One convention, where the ground ties

4. **Position: the northernmost, and then the westernmost.** Between places that the ground does not tell apart, the one farther
   north comes first, and of those the one farther west. At a sill that is the rim cell, and then the cell just beyond it.
   Where one of the equal places is a flat, its position is that of the cell through which it drains.

On ground that is the same on both sides nothing but a convention can choose. This one does not depend on the box that a map
was cut out with, on the tiling, or on the order of a sweep. It does depend on which way is north: turn the land, and what
position decided can change (`DH_REVIEW_REPORT.md` has the numbers for one DEM). It cannot hold through resampling or
reprojection, which change the cells.

**The code goes by cell number, the lower first.** So cells must be numbered from north to south, and along each row from west to
east. A north-up raster in row-major order is, and the programs here refuse a raster stored another way. A caller that
builds a network checks its own numbering with `NumberedNorthThenWest`.

**One thing a pit decides.** Two leaves of one merged depression can cross onto the same rim cell alike, so that their two
outlets are equal in every key of the sill. The leaf with the lower pit cell then comes first. It matters in one rare case
(a ring of three or more full depressions), and names which of two leaves, both in a depression that is already full, a
spill is first sent into. Leaves with no pit cells, which no flood here makes, fall back to their labels.

## How often position decides

`dephier.exe` and `dephier_ties.exe` count it and map it for any DEM (`<prefix>-by-position.tif`, `-by-position-sills.csv`), and
a caller of the library gets the choices between sills from `ConstructHierarchy`. On measured elevations it is rare: 37
sloping cells and no sill or flat of the Minneopa Creek DEM (925,955 cells). On elevations rounded to 1 m it decides
thousands. Many such choices say that the elevations are too coarse to tell where the water goes.

## What the rules were chosen over

- The order in which a sweep happens to reach cells, as in the first Depression Hierarchy: it differs between a serial and
  a tiled build. Agreement with that version where there are ties is not a reason for anything here.
- The elevation of the pits on either side (issue 7): tried, and not adopted.
- Slope in place of elevation beyond a sill: the hierarchy is of elevations.
- More than two depressions merging at one node: the tree stays binary. Equal sills make merged depressions of no height
  between them.
