//WHERE WATER CROSSES FROM ONE DEPRESSION INTO ANOTHER, and which of two ways out it
//takes.
//
//Every build of the hierarchy (raster, tiled, MPI, network) asks the same two
//questions: of all the places where water can cross from one depression into a
//certain other, which does it use; and of all the ways out of one full depression,
//which does it take. Both are answered here, once, by the order of `Sill`. An `Outlet` can be made only from a
//`Sill`, so code that leaves out one of the keys does not compile.
//
//THE ORDER:
//  1. `out_elev`: the water reaches the lower sill first.
//  2. `beyond_elev`: of sills at one elevation, it goes over the one with the lower
//     ground beyond. A flat is one place, as it is in the flood (flood_order.hpp): where
//     the water comes to a flat, the ground beyond is the lowest ground beside that flat.
//  3. POSITION, where the ground does not decide: of sills that agree in both, the one
//     whose rim cell, `out_cell`, is the northernmost, and of those the westernmost; and
//     then the one whose cell beyond, `onto_cell`, is. It does not depend on the box the
//     terrain was cut out with, on the tiling, or on the order in which the flood arrived.
//THE CODE GOES BY CELL NUMBER for this, the lower one first. So cells must be numbered from
//north to south, and along each row from west to east. A north-up raster in row-major order
//is, and so is any selection of its cells listed in that order. The caller sees to it: a
//cell number does not say where the cell lies.
//Position is a convention. On ground that is the same on both sides nothing but a
//convention can choose. Two ways out of one depression that agree in all of this lead to
//the same cell. The pits of the depressions play no part in the order of sills. They
//settle one thing that this order leaves open: between equal outlets of two leaves of one
//merged depression, which leaf is named (dephier.hpp, ConstructHierarchy).
//
//Between ways out of DIFFERENT depressions the first key alone has a meaning: the lower
//one is reached first. ConstructHierarchy uses the others only for the choice that each
//depression makes among its own.
//
//A CROSSING HAS A DIRECTION, because what lies beyond the sill depends on the side the
//water comes from. A rim cell belongs to one of the two depressions. Water that leaves
//the depression that owns it lands on the neighbor's cell. Water that enters over it
//runs on as the rim cell's own water does. The lower of the two cells that touch is
//the ground beyond in the first case only; in the second it is ground that the water
//has just left.
#pragma once

#include <limits>

namespace richdem::dephier {

template<class elev_t, class cell_t>
struct Sill {
  elev_t out_elev;    //Elevation that the water must reach to cross
  elev_t beyond_elev; //Elevation of the ground it comes to when it has crossed
  cell_t out_cell;    //The cell it stands on when it crosses
  cell_t onto_cell;   //The cell of the depression beyond that it comes to first

  //Whether the ground leaves the choice between two sills to position
  bool ties_with(const Sill &o) const { return out_elev==o.out_elev && beyond_elev==o.beyond_elev; }

  friend bool operator<(const Sill &a, const Sill &b){
    if(a.out_elev   !=b.out_elev   ) return a.out_elev   <b.out_elev;
    if(a.beyond_elev!=b.beyond_elev) return a.beyond_elev<b.beyond_elev;
    if(a.out_cell   !=b.out_cell   ) return a.out_cell   <b.out_cell;
    return a.onto_cell<b.onto_cell;
  }
  friend bool operator==(const Sill &a, const Sill &b){
    return a.out_elev==b.out_elev && a.beyond_elev==b.beyond_elev && a.out_cell==b.out_cell && a.onto_cell==b.onto_cell;
  }
};

//Water crosses from cell `from` to cell `to`, which touch. The sill is the higher of
//the two; of two at one elevation, the one with the lower number, so that both
//directions name the same cell. `onward_of_to` is the elevation of the first lower
//ground that the water of `to` comes to: that of the cell that receives it, or, on a flat,
//the lowest ground beside the flat. It is the elevation of `to` itself for a pit or the
//ocean, where the water stays.
template<class elev_t, class cell_t>
Sill<elev_t,cell_t> SillCrossed(
  const elev_t elev_from, const cell_t from,
  const elev_t elev_to,   const cell_t to,
  const elev_t onward_of_to
){
  if(elev_from>elev_to)
    return {elev_from, elev_to, from, to};
  return {elev_to, onward_of_to, (elev_from==elev_to && from<to) ? from : to, to};
}

//Water leaves over an exit beside `cell`: a way out that acts as an ocean cell at `level`
//would (network_hierarchy.hpp). There is no cell outside to name, so the sill is `cell`
//whether its ground or the level is the higher, and by position the outside comes after
//any cell.
template<class elev_t, class cell_t>
Sill<elev_t,cell_t> SillAtExit(const elev_t elev, const cell_t cell, const elev_t level){
  return {elev>level ? elev : level, level, cell, std::numeric_limits<cell_t>::max()};
}

//Keep, for each pair of depressions and direction, the first sill that water crosses.
//`table` is any map from such a pair to a Sill, or to something that holds one and is
//ordered by it first. The result does not depend on the order of the calls.
template<class Table, class Pair, class sill_t>
void KeepLowestSill(Table &table, const Pair &pair, const sill_t &sill){
  const auto [known, is_new] = table.try_emplace(pair, sill);
  if(!is_new && sill<known->second)
    known->second = sill;
}

}
