//THE ORDER IN WHICH THE FLOOD TAKES PLACES OF EQUAL ELEVATION.
//
//The flood takes the lowest place first. Where several are equally low:
//  1. exits, where water leaves a network (network_hierarchy.hpp);
//  2. cells that the flood has reached, those that it reached from the highest ground first;
//  3. ocean cells;
//  4. pits that it has not reached.
//What is still equal goes by cell number, the highest first.
//
//Barnes et al. took the place that was added to the queue last. That is this order, for the pits are
//added before the flood starts and the flood climbs, so what it added last it reached from the
//highest ground. But "last" also depends on how the map was swept wherever the ground does not
//decide, and so on where the map is cut. Here the cell number decides that: cells keep their order in
//any box or tile, so the flood takes them in the same order in all of them.
//
//The ocean cells are the one departure: they too were added before the flood, after which the pits
//were. Here they come before the pits.
//
//So a pit becomes a depression only when no cell that has a label is left to take at its elevation.
//By then the flood has spread over every flat that it had reached there, and a pit still without a
//label is on a flat with only higher ground around it. A depression is therefore always deeper than
//its sill: none is made that could hold no water.
#pragma once

#include <cstdint>

namespace richdem::dephier {

template<class elev_t>
struct FloodPlace {
  enum class Kind : std::uint8_t { UNREACHED_PIT, OCEAN_CELL, REACHED, EXIT }; //The last is taken first

  elev_t        from;  //The elevation of the cell that it was reached from. Its own if it was not reached.
  std::uint32_t cell;
  Kind          kind;

  static FloodPlace unreached_pit(const std::uint32_t cell, const elev_t elev) { return {elev, cell, Kind::UNREACHED_PIT}; }
  static FloodPlace ocean_cell   (const std::uint32_t cell, const elev_t elev) { return {elev, cell, Kind::OCEAN_CELL}; }
  static FloodPlace reached      (const std::uint32_t cell, const elev_t from) { return {from, cell, Kind::REACHED}; }
  static FloodPlace exit_at      (const std::uint32_t cell, const elev_t elev) { return {elev, cell, Kind::EXIT}; }

  //Among places of equal elevation, the queue (radix_heap.hpp) gives the greatest first
  bool operator<(const FloodPlace &o) const {
    if(kind!=o.kind) return kind<o.kind;
    if(from!=o.from) return from<o.from;
    return cell<o.cell;
  }
};

}
