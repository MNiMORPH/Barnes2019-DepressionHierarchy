# Benchmarks

There is one mode. The tiled and MPI builds give the serial hierarchy, whatever the tiling, and each rank holds its own
columns and one more on each side. Until 2026-12-27 there were three modes, which traded memory against exactness (no replay,
capped replay, uncapped replay). What replaced them is described in `tools/dh_drainage.hpp`: each flat is decided once, from
the cells around it, and each other cell goes to its lowest neighbor. The old sweeps are in this file's git history.

## Time and memory, against the replay

One tile of four, one thread, on a laptop. "Tile flood" is the serial flood on the tile alone, for scale; the tiled build no
longer runs it. "Replay" is the old exact mode, with its growing halo. "Now" includes the joining across tiles. All in
milliseconds; "columns held" counts the tile's own.

| ground | tile flood | replay | now | columns held, replay | columns held, now |
|---|---|---|---|---|---|
| smooth relief, 1 mm steps, 400 x 200 | 1.1 | 24.3 | 1.2 | 400 of 400 | 102 |
| the same, 1 m steps | 1.2 | 12.7 | 1.2 | 400 of 400 | 102 |
| the same, 10 m steps | 1.7 | 10.4 | 1.5 | 400 of 400 | 102 |
| terraces, 1200 x 1200 | 37.7 | 218 | 29.3 | 1200 of 1200 | 302 |
| eight levels at random, 1200 x 1200 | 104 | 358 | 28.5 | 1200 of 1200 | 302 |
| white noise, 1200 x 1200 | 130 | 3017 | 24.1 | 1200 of 1200 | 302 |
| one plain, 1200 x 1200 | 42.3 | 226 | 26.9 | 1200 of 1200 | 302 |

The labels were the same, cell for cell, in every row. The grids are synthetic. Not measured: a real DEM of production size,
or messages between nodes.

## What crosses the seams

Between neighboring ranks, three single columns: the lowest elevation at or beside each cell, the flat it is in, and its
place in the order of the flood. To rank 0 and back: the flats that touch a seam, and where the drainage of the cells beside
a seam goes. So each message grows with the height of the grid, and what rank 0 joins grows with the number of seams times
that height, never with the area of a tile. The outlets, the leaves, and the tree are as before: O(#depressions) on rank 0.
