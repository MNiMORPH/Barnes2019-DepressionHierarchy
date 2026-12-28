//THE CELLS OF EACH LEAF DEPRESSION IN THE ORDER IN WHICH WATER COVERS THEM.
//
//A depression fills from its lowest cell up, and all its cells of one elevation go under
//together. So the order is by elevation, and it needs no flood: every cell of a leaf drains
//to the pit over cells that are no higher than itself, so the cells of a leaf below any
//water level are one pool.
//
//This is a reading of a hierarchy, and not part of one. It takes each cell's leaf depression
//and its elevation, which every build gives (raster, network, tiled), and changes neither.
//A model that turns a volume of water into a water level uses it in place of an order of its
//own, so that the model and the hierarchy mean the same cells by "one level".
//
//  cell       every cell that is in a depression, once: leaf by leaf, and each leaf from its
//             lowest cell up. Cells of one elevation are a GROUP, and within a group the
//             order is by position, the lowest cell number first (the northernmost, then the
//             westernmost: sill.hpp). Every cell of the leaf is here, those above its sill
//             too. A cell that drains to the ocean without entering a depression is not.
//  first      leaf d's cells are cell[first[d]] up to, not including, cell[first[d+1]]. A
//             merged depression has none of its own: its cells are those of its leaves, and
//             its order is the same one over all of them together. So a caller merges the
//             leaves' lists by elevation, takes cells of one elevation by cell number, and
//             counts as one level the cells that are equal as numbers, whichever leaf each
//             is in.
//  new_level  1 where a cell begins a group: at a leaf's first cell, and where a cell is
//             higher than the one before it. Equal means equal as numbers, as in the
//             hierarchy's own rules, and with no tolerance. 0.0 and -0.0 are equal.
//
//    for(std::size_t i=order.first[d]; i<order.first[d+1]; i++){
//      if(order.new_level[i]) ...;   //The water has covered a level, and comes to the next
//      ... order.cell[i] ...
//    }
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace richdem::dephier {

struct FillingOrder {
  std::vector<std::uint32_t> cell;
  std::vector<std::size_t>   first;
  std::vector<std::uint8_t>  new_level;
};

//`leaf_of(c)`: the leaf depression of cell c, as the hierarchy's label array has it. A cell
//counts if this is one of the depressions 1 .. depressions-1: not the ocean (0), and not a
//cell without a depression. `elevation_of(c)`: its elevation.
template<class LeafOf, class ElevationOf>
FillingOrder CellsInFillingOrder(
  const std::size_t  cells,
  const std::size_t  depressions,
  const LeafOf      &leaf_of,
  const ElevationOf &elevation_of
){
  if(cells>=UINT32_MAX)
    throw std::runtime_error("filling order: too many cells for a 32-bit cell number");
  const auto counts = [&](const std::size_t c){ const std::size_t d = leaf_of(c); return d>0 && d<depressions; };

  FillingOrder order;
  order.first.assign(depressions+1, 0);
  for(std::size_t c=0;c<cells;c++)
    if(counts(c))
      order.first[static_cast<std::size_t>(leaf_of(c))+1]++;
  for(std::size_t d=0;d<depressions;d++)
    order.first[d+1] += order.first[d];

  //Each leaf's cells in the order of their numbers, and then by elevation without disturbing
  //that among equals
  order.cell.resize(order.first[depressions]);
  std::vector<std::size_t> next(order.first.begin(), order.first.end()-1);
  for(std::size_t c=0;c<cells;c++)
    if(counts(c))
      order.cell[next[static_cast<std::size_t>(leaf_of(c))]++] = static_cast<std::uint32_t>(c);
  order.new_level.assign(order.cell.size(), 0);
  for(std::size_t d=0;d<depressions;d++){
    const auto from = order.cell.begin()+static_cast<std::ptrdiff_t>(order.first[d]);
    const auto to   = order.cell.begin()+static_cast<std::ptrdiff_t>(order.first[d+1]);
    std::stable_sort(from, to, [&](const std::uint32_t a, const std::uint32_t b){ return elevation_of(a)<elevation_of(b); });
    for(std::size_t i=order.first[d];i<order.first[d+1];i++)
      order.new_level[i] = i==order.first[d] || elevation_of(order.cell[i-1])<elevation_of(order.cell[i]);
  }
  return order;
}

}
