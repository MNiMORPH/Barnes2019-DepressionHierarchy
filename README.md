[![DOI](https://zenodo.org/badge/179896888.svg)](https://zenodo.org/badge/latestdoi/179896888)

Depression Hierarchies
======================

A depression hierarchy is the tree of the closed depressions of a landscape: each depression with the cells that drain to it,
the sill over which it spills, the volume it holds, and the depression that it merges with or spills into when it is full.
This repository computes one, in C++, as a header-only library:

 * **of a raster** (`GetDepressionHierarchy`, in `include/dephier/dephier.hpp`), as in the manuscript below;
 * **of any network of cells**, with exits where water leaves and cells of different areas (`GetNetworkDepressionHierarchy`): see
   "Depression hierarchy of a network of cells";
 * **of a raster cut into tiles**, on one machine or over MPI, with the result of the serial build: see "Distributed (parallel)
   build". These two are programs, and not yet a library to call.

Where elevations tie, the hierarchy follows stated rules, the same in every build: [`RULES.md`](RULES.md). The programs count and
map where the last of them, a convention, was needed. What has changed since version 1.0 is in [`CHANGELOG.md`](CHANGELOG.md).
To cite it: [`CITATION.cff`](CITATION.cff).

The manuscript this began with
------------------------------

**Title of Manuscript**:
 * Computing water flow through complex landscapes, Part 2: Finding hierarchies in depressions and morphological segmentations (doi: [10.5194/esurf-8-431-2020](https://doi.org/10.5194/esurf-8-431-2020); as a discussion paper, [10.5194/esurf-2019-34](https://doi.org/10.5194/esurf-2019-34))

**Previous Manuscripts**:
 * Computing water flow through complex landscapes – Part 1: Incorporating depressions in flow routing using FlowFill (doi: [10.5194/esurf-7-737-2019](https://doi.org/10.5194/esurf-7-737-2019))

**Subsequent Manuscripts**
 * Computing water flow through complex landscapes, Part 3: Fill-Spill-Merge: Flow routing in depression hierarchies (doi: [10.5194/esurf-9-105-2021](https://dx.doi.org/10.5194/esurf-9-105-2021))

**Authors**: Richard Barnes, Kerry Callaghan, Andrew Wickert

**Corresponding Author**: Richard Barnes (richard.barnes@berkeley.edu)

**Code Repositories**
 * [Author's GitHub Repository](https://github.com/r-barnes/Barnes2019-DepressionHierarchy)

This repository contains a reference implementation of the algorithms presented
in the manuscript above, along with information on acquiring the various
datasets used, and code to perform correctness tests.



Abstract
--------

Depressions – inwardly-draining regions of digital elevation models – present
difficulties for terrain analysis and hydrological modeling. Analogous
"depressions" also arise in image processing and morphological segmentation
where they may represent noise, features of interest, or both. Here we provide a
new data structure – the depression hierarchy – that captures the full topologic
and topographic complexity of depressions in a region. We treat depressions as
networks, in a way that is analogous to surface-water flow paths, in which
individual sub-depressions merge together to form meta-depressions in a process
that continues until they begin to drain externally. The hierarchy can be used
to selectively fill or breach depressions, or to accelerate dynamic models of
hydrological flow. Complete, well-commented, open-source code and correctness
tests are available on Github and Zenodo.

Prerequisites
-------------

Although GDAL is not required to use the library, it is needed to run the
example program.

Install the prerequisites

### Linux

    sudo apt install libgdal-dev cmake

### Mac

    brew install gdal libomp cmake

Compilation
-----------

Ensure you have a working compiler.

The following compilers are known to work: GCC7.5.0, GCC8.4.0, GCC9.3.0

The following compilers are known to be too old: GCC5.4.0

Next, be sure to acquire submodules either upon initially obtaining the repository:

    git clone --recurse-submodules -j8 https://github.com/r-barnes/Barnes2019-DepressionHierarchy.git

Or afterwards by using the following within the repository itself:

    git submodule update --init --recursive

Afterwards, compile:

    mkdir build
    cd build
    # -DUSE_GDAL is optional
    cmake -DCMAKE_BUILD_TYPE=Release -DUSE_GDAL=On ..
    make -j 4 #Set to number of CPUs for a faster compilation

Run the tests with `ctest` in that folder, or build and test in one step with `./run_tests.sh` from the top of the repository.

To use the library in another CMake project, take this repository in with `add_subdirectory` and link the target `dephier`.
Only the headers come with it; the project provides RichDEM, version 3 or later (this repository builds and tests with
`v3.0.0rc1`, its submodule).

Run with:

    ./build/dephier.exe <Input> <Output Prefix> <Ocean Level>

`<INPUT>` can be any file that GDAL can read.

`<Output Prefix>` is a name such as `temp/out` which is used to prefix the
following output files:

 * `temp/out-label.tif`: A file showing the depression hierarchy leaf label of each cell in the DEM
 * `temp/out-graph.csv`: A CSV file showing the topological relationships of the depression hierarchy's depressions
 * `temp/out-by-position.tif`: Where the ground ties, so that position decided. 0: the ground decided. 1: a sloping cell
   with equal lowest neighbors. 2: a flat with equal ways off it. 3: the sill of a leaf depression with another as good.
   4: the same for a merged depression. NoData (255): ocean.
 * `temp/out-by-position-sills.csv`: A point for each choice between sills: the one taken and the next as good, with the
   depressions that they lead to

The program also prints how many choices position decided. Only choices between different depressions count. Many of them
mean that the elevations are too coarse to tell where the water goes.

The DEM must be north-up: rows from north to south, columns from west to east. Others are refused, with the
`gdalwarp` command that writes a north-up copy of the same cells.

`<Ocean Level>` is the elevation of the ocean within the dataset All cells having this elevation are considered to be part of the ocean.

Depression hierarchy of a network of cells
==========================================

The hierarchy does not need a raster. `GetNetworkDepressionHierarchy` (in
`include/dephier/network_hierarchy.hpp`) takes any network of cells: each cell's
elevation, area, and neighbors, and the **exits** where water leaves. It needs no ocean
cells and no full grid, so it can take an irregular watershed with outlets on its edge.
Volumes are weighted by cell area. `include/dephier/network_of_cells.hpp` makes a network
from a list of rectangular cells or from a raster; a raster, as a network, has the
hierarchy that `GetDepressionHierarchy` gives it. Header-only, C++20, no GDAL.

    #include <dephier/network_of_cells.hpp>
    namespace dh = richdem::dephier;

    // Six cells in a row. Water leaves past the left end above 3 m, and to the sea past the right end.
    dh::ListedCells cells{{0,1,2,3,4,5}, {0,0,0,0,0,0}, {3,1,5,2,4,3.5}, {1,1,1,1,1,1}, {0,0,0,0,0,0}};
    const auto net = dh::NetworkOfCells(cells, [](int x, int y, float ground){
      if(y!=0) return dh::Exit{};                              // a wall
      return x<0 ? dh::Exit{2, 3.0f} : dh::Exit{1, 0.0f};      // {a kind that you choose, level in m}
    });
    const auto h = dh::GetNetworkDepressionHierarchy(net);     // h.deps, h.label, h.receiver, h.spill_leaves_by, ...

**In what order do a depression's cells go under water?** `CellsInFillingOrder` (in `include/dephier/filling_order.hpp`) lists
the cells of each leaf depression from the lowest up, each once, and marks where a new level begins: cells of one elevation
go under together. It reads a hierarchy and changes nothing in it, and works on a raster's or a network's alike:

    const auto order = dh::CellsInFillingOrder(net, h);        // or (dem, label, deps) for a raster
    for(std::size_t i=order.first[d]; i<order.first[d+1]; i++) // the cells of leaf d
      if(order.new_level[i]) { /* the water comes to the next level */ }

A model that turns a volume of water into a water level can use this in place of an order of its own, so that it and the
hierarchy mean the same cells by one level.

Which way does a full depression spill when several sills tie? In every build here
(raster, network, tiled, and MPI), over the one with the lowest ground beyond it,
and a flat rim counts as one place. If that ties too, the northernmost, and then the westernmost: a
convention, whose uses `dephier.exe` and `dephier_ties.exe` count and map. The rule is defined once, in
`include/dephier/sill.hpp`. A network's cells must be numbered from north to south, and then from west to east.

Distributed (parallel) build — worked example: Corsica
======================================================

This fork adds a **distributed-memory (MPI) DepressionHierarchy build** so the DH
can be computed for DEMs too large to hold on one node: the grid is tiled across
ranks, each rank holds only `O(N/P) + O(boundary)`, and the per-tile results are
stitched into one hierarchy. See `archive/PARALLEL_DEPHIER_PLAN.md` and `ENHANCEMENTS.md`.

The example below runs on **Corsica at GEBCO 30″** — the same clip the
[Water Table Model (WTM)](https://github.com/KCallaghan/WTM) uses for its island
example — so the depressions here are exactly the basins WTM's Fill-Spill-Merge
fills with lakes.

| | |
|:---:|:---:|
| ![Corsica topography](examples/corsica/corsica_topo.png) | ![Corsica depression hierarchy](examples/corsica/corsica_depressions.png) |
| **Input:** GEBCO 30″, 156×240, land floored to ≥0.5 m, flat ocean at 0. | **Output:** 153 closed depressions. Dashed lines = a 3-tile parallel decomposition. |

**Parallel vs. serial.** The distributed build is validated against the serial
`GetDepressionHierarchy` as the differential oracle. On this clip:

| build | depression tree | total depression volume | every cell's depression, and flow direction |
|---|---|---|---|
| serial (1 tile) | 162 nodes (153 basins) | 4794 | |
| distributed, 2, 3, or 4 tiles | **162 nodes (bit-identical)** | **4794 (=serial)** | as serial |

The result does not depend on the tiling, and there is no setting to choose.

**Ties are not settled as in the original Depression Hierarchy.** Where the ground is level or sills are equally high, the
original took whichever cell its sweep came to first. Here the ground decides, by rules that give one answer however the
map is swept or cut: [`RULES.md`](RULES.md). On ground without ties nothing changes.

How the build is validated at *every* scale — bit-identity against serial where serial
can run, and split-invariance where it can't — is written up in `VALIDATION.md`. Time and
memory are in `BENCHMARKS.md`.

**Reproduce:**

    python3 examples/corsica/make_corsica.py                 # regenerate corsica.tif from the WTM clip
    ./build/dephier.exe examples/corsica/corsica.tif out/corsica 0   # serial DH + -label.tif
    ./build/dephier_mpi.exe examples/corsica/corsica.tif 0 52,104    # distributed DH (3 tiles) vs serial

The figures are produced from `out/corsica-label.tif` (the per-cell depression
label the serial tool writes).
