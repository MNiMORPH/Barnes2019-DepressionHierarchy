//THE ORDER IN WHICH THE FLOOD TAKES PLACES OF EQUAL ELEVATION.
//
//The flood takes the lowest place first. Where several are equally low:
//  1. cells that the flood has reached, those that it reached from the lowest ground first;
//  2. exits, where water leaves a network (network_hierarchy.hpp), and then ocean cells: both are
//     ground at the very elevation that is being taken, with nothing lower known beyond;
//  3. pits that it has not reached.
//What is still equal goes by position, the northernmost first and then the westernmost, as at a sill. The code goes by
//cell number, and the caller numbers the cells in that order (sill.hpp).
//
//So where several waters come to a flat, it goes with the one that has the lowest ground beside it, as a
//full depression does at its sill (sill.hpp). This says which depression the flat belongs to. How water
//runs across it is another matter.
//
//The reason for the order is that the ground alone decides it, down to the position, which is
//the same in any box or tile. So a map has one answer, however it is swept or cut, and the answer for
//a flat can be read from the cells around it without a flood (tools/dh_drainage.hpp).
//
//DEPRESSIONS ARE NOT MARKED AS IN THE ORIGINAL DEPRESSION HIERARCHY (Barnes et al.), which took the place
//that was added to the queue last. Since the flood climbs, that was often the one that it reached from the
//highest ground, and otherwise an accident of the sweep. Agreement with the original is not a reason for
//any rule here.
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
  enum class Kind : std::uint8_t { UNREACHED_PIT, OCEAN_CELL, EXIT, REACHED }; //The last is taken first

  elev_t        from;  //The elevation of the cell that it was reached from. Its own if it was not reached.
  std::uint32_t cell;
  Kind          kind;

  static FloodPlace unreached_pit(const std::uint32_t cell, const elev_t elev) { return {elev, cell, Kind::UNREACHED_PIT}; }
  static FloodPlace ocean_cell   (const std::uint32_t cell, const elev_t elev) { return {elev, cell, Kind::OCEAN_CELL}; }
  static FloodPlace reached      (const std::uint32_t cell, const elev_t from) { return {from, cell, Kind::REACHED}; }
  static FloodPlace exit_at      (const std::uint32_t cell, const elev_t elev) { return {elev, cell, Kind::EXIT}; }

  //Whether the ground leaves the choice between two places of equal elevation to position
  bool ties_with(const FloodPlace &o) const { return kind==o.kind && from==o.from; }

  //Among places of equal elevation, the queue (radix_heap.hpp) gives the greatest first
  bool operator<(const FloodPlace &o) const {
    if(kind!=o.kind) return kind<o.kind;
    if(from!=o.from) return o.from<from;
    return o.cell<cell;
  }
};

}
