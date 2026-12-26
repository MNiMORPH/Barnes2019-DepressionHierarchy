// dh_replay -- the flood's labeling of cells, on its own: which cells fall to one leaf depression, and which cell
// is that leaf's pit. FloodAndAssignDepressions decides this while it also finds the outlets; a tiled build needs
// only this part of it, over a window of columns, to give the cells of a flat that a seam cuts to the depressions that
// the serial build gives them to (DH_FLAT_PARTITION_REPLAY).
//
// Used by the in-process stitch (whole grid), the distributed harness (each rank's columns and halo), and the two
// checks that hold it equal to the serial flood (flat_partition_replay_proof, flat_label_distributed).
//
// It takes cells in the serial flood's order: by elevation, and among equals by dephier/flood_order.hpp, on GLOBAL
// cell numbers.
#pragma once

#include <dephier/flood_order.hpp>

#include <algorithm>
#include <cstdint>
#include <map>
#include <vector>

// What a cell drains to, in a replay: a pit, by its global cell number (y*W+x), or the ocean. A pit's number means the
// same in every window, so labels from different windows compare as they are.
using replay_pit_t = std::int64_t;
constexpr replay_pit_t REPLAY_OCEAN = -1;
constexpr replay_pit_t REPLAY_NONE  = -2;   // not reached; none is left when the replay is done

// Columns [x0,x1) of a grid of W x H cells, D8. elev(x,y) and is_ocean(x,y) take global columns. The label of
// (x,y) is at (x-x0)*H+y. Cells outside the window are treated as if they were not there.
template<class Elev, class IsOcean>
std::vector<replay_pit_t> ReplayFloodLabels(int x0, int x1, int W, int H, Elev elev, IsOcean is_ocean){
  using Place = richdem::dephier::FloodPlace<float>;
  std::vector<replay_pit_t> label(static_cast<std::size_t>(x1-x0)*H, REPLAY_NONE);
  const auto at   = [&](int x,int y) -> replay_pit_t& { return label[static_cast<std::size_t>(x-x0)*H+y]; };
  const auto cell = [&](int x,int y){ return static_cast<std::uint32_t>(y)*W+x; };
  const auto for_neighbors = [&](int x,int y, auto f){
    for(int ny=std::max(0,y-1);ny<=std::min(H-1,y+1);ny++)
    for(int nx=std::max(x0,x-1);nx<=std::min(x1-1,x+1);nx++)
      if(nx!=x || ny!=y) f(nx,ny);
  };

  std::map<float,std::vector<Place>> waiting;   // elevation -> what is to be taken there
  for(int y=0;y<H;y++) for(int x=x0;x<x1;x++){
    if(is_ocean(x,y)){
      at(x,y) = REPLAY_OCEAN;
      waiting[elev(x,y)].push_back(Place::ocean_cell(cell(x,y), elev(x,y)));
      continue;
    }
    bool has_lower = false;
    for_neighbors(x,y,[&](int nx,int ny){ has_lower = has_lower || elev(nx,ny)<elev(x,y); });
    if(!has_lower) waiting[elev(x,y)].push_back(Place::unreached_pit(cell(x,y), elev(x,y)));
  }

  while(!waiting.empty()){
    const float level = waiting.begin()->first;
    auto here = std::move(waiting.begin()->second);
    waiting.erase(waiting.begin());
    std::sort(here.begin(), here.end());                // the greatest is taken first, from the back
    while(!here.empty()){
      const auto c = here.back().cell;
      here.pop_back();
      const int x = static_cast<int>(c%W), y = static_cast<int>(c/W);
      if(at(x,y)==REPLAY_NONE) at(x,y) = static_cast<replay_pit_t>(c);   // nothing reached it: a pit
      const auto mine = at(x,y);
      for_neighbors(x,y,[&](int nx,int ny){
        if(at(nx,ny)!=REPLAY_NONE) return;
        at(nx,ny) = mine;
        (elev(nx,ny)==level ? here : waiting[elev(nx,ny)]).push_back(Place::reached(cell(nx,ny), level));
      });
    }
  }
  return label;
}
