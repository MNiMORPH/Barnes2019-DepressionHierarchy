//THE DEPRESSION HIERARCHY OF ANY NETWORK OF CELLS.
//
//GetDepressionHierarchy (dephier.hpp) floods the land from its pits and the ocean
//upward, and joins depressions where their waters meet. None of that needs rows and
//columns: it needs, for each cell, its ground, its area, and the cells that water can
//run to. That is what this takes. A raster is one such network (network_of_cells.hpp),
//and as a network it has the raster's hierarchy.
//
//The hierarchy is assembled by ConstructHierarchy and the sills are ordered by
//sill.hpp, both shared with the raster and distributed builds. Three things are the
//network's own: the receiver of a cell is a cell, not a direction; water can leave by
//an exit, so that a network needs no ocean cells; and volumes are weighted by area.
//
//First written for the Water Table Model (WTM, src/network_hierarchy.hpp). Needs C++20.
//No GDAL.
#pragma once

#include "dephier.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace richdem::dephier {

using NetworkCell = flat_c_idx;

//What a cell's receiver can be other than a cell: none (a pit, or the ocean), or the
//outside, by the cell's exit.
constexpr NetworkCell NO_RECEIVER = NO_VALUE;
constexpr NetworkCell DRAINS_OUT  = NO_RECEIVER - 1;

//AN EXIT is where water leaves the network at a cell, once it stands above the exit's
//level. It acts as an ocean cell of that elevation beside the cell would: the sill is
//the higher of the level and the cell's ground. Its kind is a small number that means
//something to the caller only. It is passed through, so that the caller can tell apart
//the water that leaves by exits of different kinds. The number has one other use: where
//two ways out agree in everything else, the smaller comes first.
using exit_kind_t = std::uint8_t;
constexpr exit_kind_t NO_EXIT = 0;

//The cells are 0 .. cells()-1. NUMBER THEM FROM NORTH TO SOUTH, and those of one row from
//west to east. Their numbers, and the order of a cell's neighbors, decide between equals
//and nothing else, and equals go by position (sill.hpp). In another order (by region or by
//rank, say) the hierarchy is still a right one, but its ties go by that order instead.
struct SurfaceNetwork {
  std::vector<float>        elevation;  //m
  std::vector<double>       area;       //m2
  std::vector<std::uint8_t> ocean;      //1: an ocean cell, where the flooding starts. A network may have none.
  std::vector<exit_kind_t>  exit_kind;  //NO_EXIT where water cannot leave
  std::vector<float>        exit_level; //m; read only where there is an exit
  std::vector<std::size_t>  first;      //cells()+1 of them: cell c's neighbors are neighbor[first[c]] up to
  std::vector<NetworkCell>  neighbor;   //but not including neighbor[first[c+1]]
  exit_kind_t ocean_kind = NO_EXIT;     //The kind that water reaching an ocean cell leaves by. Must be given if there are any.

  std::size_t cells() const { return elevation.size(); }
  std::span<const NetworkCell> neighbors_of(const std::size_t c) const {
    return {neighbor.data()+first[c], first[c+1]-first[c]};
  }
};

//A depression of a network. A caller that keeps more for each depression derives its
//own record from this one and names it as `dep_t` below. `total_elevation` is not used:
//the volume of cells of different areas does not follow from it.
struct NetworkDepression : Depression<float> {
  double dep_area = 0;               //Area of the cells in the depression and its children, m2
};

template<class dep_t = NetworkDepression>
struct NetworkHierarchy {
  std::vector<dep_t>       deps;         //deps[0] is the ocean, and everything outside
  std::vector<dh_label_t>  label;        //Per cell: its leaf depression, or OCEAN
  std::vector<dh_label_t>  final_label;  //Per cell: the smallest depression that floods it, or OCEAN
  std::vector<NetworkCell> receiver;     //Per cell: where its water runs, or NO_RECEIVER, DRAINS_OUT

  //WHICH WAY THE WATER LEAVES the network
  std::vector<exit_kind_t> cell_leaves_by;  //Per cell: for what runs off it. NO_EXIT where that ends in a depression.
  std::vector<exit_kind_t> spill_leaves_by; //Per depression: for what spills from it. NO_EXIT where that goes to another.
};

//Refuses a network that the flooding cannot be right on. Water that can run from a to b
//must be able to run from b to a: the flood climbs a connection in the direction opposite
//to the one the water takes down it, so a connection written at one end only would be
//used or missed by which end is lower.
inline void CheckNetwork(const SurfaceNetwork &net){
  const auto refuse = [](const std::string &why){ throw std::runtime_error("depression hierarchy: "+why); };
  const std::size_t n = net.cells();
  if(n>=DRAINS_OUT)
    refuse("too many cells for a 32-bit cell number");
  if(net.area.size()!=n || net.ocean.size()!=n || net.exit_kind.size()!=n || net.exit_level.size()!=n
     || net.first.size()!=n+1 || net.first[0]!=0 || net.first[n]!=net.neighbor.size())
    refuse("the network's arrays do not have one entry for each cell");
  for(std::size_t c=0;c<n;c++){
    if(net.first[c]>net.first[c+1])
      refuse("the neighbor list of cell "+std::to_string(c)+" ends before it starts");
    if(std::isnan(net.elevation[c]) || (net.exit_kind[c]!=NO_EXIT && std::isnan(net.exit_level[c])))
      refuse("cell "+std::to_string(c)+" has no elevation, or an exit with no level");
    if(net.ocean[c] && net.ocean_kind==NO_EXIT)
      refuse("the network has ocean cells, but no kind of exit is given for the water that reaches them");
  }
  for(const auto b: net.neighbor)
    if(b>=n)
      refuse("a neighbor list names cell "+std::to_string(b)+", which does not exist");
  for(std::size_t c=0;c<n;c++)
    for(const auto b: net.neighbors_of(c)){
      bool back = false;
      for(const auto a: net.neighbors_of(b))
        back = back || a==c;
      if(!back)
        refuse("cell "+std::to_string(c)+" has "+std::to_string(b)+" as a neighbor, but not the other way around");
    }
}

//The volumes of a network's depressions. Each cell goes to the smallest depression that
//floods it, and adds there the water that stands on it when that depression is full.
//Then each depression adds what its children hold, and the water above their sills.
template<class dep_t>
void CalculateNetworkVolumes(const SurfaceNetwork &net, NetworkHierarchy<dep_t> &h){
  auto &deps = h.deps;
  h.final_label.resize(net.cells());
  for(std::size_t c=0;c<net.cells();c++){
    const auto z = net.elevation[c];
    auto l       = h.label[c];
    while(l!=OCEAN && z>deps[l].out_elev)
      l = deps[l].ocean_parent ? OCEAN : deps[l].parent;
    h.final_label[c] = l;
    if(l==OCEAN)
      continue;
    deps[l].dep_area += net.area[c];
    deps[l].dep_vol  += (static_cast<double>(deps[l].out_elev)-z)*net.area[c];
    deps[l].cell_count++;
  }
  //A child comes before its parent, so its own total is complete when the parent reads it
  for(auto &dep: deps){
    if(dep.lchild==NO_VALUE)
      continue;
    for(const auto child: {dep.lchild, dep.rchild}){
      const auto &ch = deps[child];
      dep.cell_count += ch.cell_count;
      dep.dep_vol    += ch.dep_vol;
      dep.dep_vol    += (static_cast<double>(dep.out_elev)-ch.out_elev)*ch.dep_area; //Above the child's sill, on its cells
      dep.dep_area   += ch.dep_area;
    }
  }
}

//The cells of each leaf depression of a network in the order in which water covers them
//(filling_order.hpp).
template<class dep_t>
FillingOrder CellsInFillingOrder(const SurfaceNetwork &net, const NetworkHierarchy<dep_t> &h){
  return CellsInFillingOrder(net.cells(), h.deps.size(),
    [&](const std::size_t c){ return h.label[c]; },
    [&](const std::size_t c){ return net.elevation[c]; });
}

//The hierarchy of a network of cells. Follows FloodAndAssignDepressions step for step,
//the order of its seeds included.
template<class dep_t = NetworkDepression>
NetworkHierarchy<dep_t> GetNetworkDepressionHierarchy(const SurfaceNetwork &net){
  static_assert(std::is_base_of_v<NetworkDepression, dep_t>, "a network's depressions are records derived from NetworkDepression");
  CheckNetwork(net);
  const std::size_t n = net.cells();
  const auto &z       = net.elevation;

  NetworkHierarchy<dep_t> out;
  auto &deps     = out.deps;
  auto &label    = out.label;
  auto &receiver = out.receiver;
  label.assign(n, NO_DEP);
  receiver.assign(n, NO_RECEIVER);
  out.cell_leaves_by.assign(n, NO_EXIT);
  for(std::size_t c=0;c<n;c++)
    if(net.ocean[c]){
      label[c]              = OCEAN;
      out.cell_leaves_by[c] = net.ocean_kind;
    }

  //The queue gives the lowest first, and equals in the order of flood_order.hpp. An exit
  //is in it at its level. So a flat that the flood has reached goes with the lowest
  //ground beside it, and one that has only an exit at its own level drains by that. Neither
  //becomes a depression of no depth.
  PriorityQueue<float> pq;
  using Place = FloodPlace<float>;

  //The ocean cells that border land, then the pits, then the exits. From the last
  //cell to the first, because of equals the queue takes the lowest number first, from the
  //end of a list that it sorts: so there is little to sort.
  std::size_t ways_out = 0;
  for(std::size_t c=n;c-->0;){
    if(!net.ocean[c])
      continue;
    for(const auto b: net.neighbors_of(c))
      if(!net.ocean[b]){
        pq.emplace(z[c], Place::ocean_cell(c, z[c]));
        ways_out++;
        break;
      }
  }
  std::size_t pits = 0;
  for(std::size_t c=n;c-->0;){
    if(net.ocean[c])
      continue;
    bool has_lower = net.exit_kind[c]!=NO_EXIT && net.exit_level[c]<=z[c];
    for(const auto b: net.neighbors_of(c))
      has_lower = has_lower || z[b]<z[c];
    if(has_lower)
      continue;
    pq.emplace(z[c], Place::unreached_pit(c, z[c]));
    pits++;
  }
  for(std::size_t c=n;c-->0;)
    if(!net.ocean[c] && net.exit_kind[c]!=NO_EXIT){
      pq.emplace(net.exit_level[c], Place::exit_at(c, net.exit_level[c]));
      ways_out++;
    }
  if(ways_out==0)
    throw std::runtime_error("depression hierarchy: no land cell borders an ocean cell or has an exit, so water has nowhere to go");

  //Depression 0 is the ocean
  {
    auto &ocean     = deps.emplace_back();
    ocean.pit_elev  = -std::numeric_limits<float>::infinity();
    ocean.dep_label = OCEAN;
  }

  //THE CROSSINGS between depressions, the first for each pair and direction. One that
  //leads outside knows by which kind of exit the water then leaves.
  struct Crossing {
    Sill<float,NetworkCell> sill;
    exit_kind_t leaves_by;
    bool operator<(const Crossing &o) const {
      if(sill<o.sill) return true;
      if(o.sill<sill) return false;
      return leaves_by<o.leaves_by;
    }
  };
  std::unordered_map<OutletLink, Crossing, OutletHash<float>> crossings;
  crossings.reserve(3*(pits+1));

  //The elevation of the first lower ground that a labeled cell's water comes to. All cells
  //of a flat have the same. A cell that keeps its water has its own elevation.
  std::vector<float> onward = z;

  //THE FLOOD, from the lowest cell up. A cell is labeled by the first neighbor that
  //reaches it, and drains to it.
  while(!pq.empty()){
    const Place taken = pq.top_value();
    const float level = pq.top_key();
    const auto  c     = taken.cell;
    pq.pop();

    if(taken.kind==Place::Kind::EXIT){ //The outside, seen from the exit's one cell
      if(label[c]==NO_DEP){
        label[c]              = OCEAN;
        receiver[c]           = DRAINS_OUT;
        onward[c]             = level;
        out.cell_leaves_by[c] = net.exit_kind[c];
        pq.emplace(z[c], Place::reached(c, level));
      } else if(label[c]!=OCEAN){
        KeepLowestSill(crossings, OutletLink{label[c],OCEAN}, Crossing{SillAtExit(z[c], c, level), net.exit_kind[c]});
      }
      continue;
    }

    if(label[c]==NO_DEP){
      //Nothing has reached it, so it is a pit, and the first of its flat to be taken
      label[c]      = static_cast<dh_label_t>(deps.size());
      auto &dep     = deps.emplace_back();
      dep.pit_cell  = c;
      dep.pit_elev  = level;
      dep.dep_label = label[c];
    }
    for(const auto b: net.neighbors_of(c)){
      if(label[b]==NO_DEP){
        label[b]              = label[c];
        receiver[b]           = c;
        onward[b]             = level<z[b] ? level : onward[c];
        out.cell_leaves_by[b] = out.cell_leaves_by[c];
        pq.emplace(z[b], Place::reached(b, level));
      } else if(label[b]!=label[c] && label[c]!=OCEAN){
        //The water of c's depression crosses to b's. The other direction is seen from b.
        KeepLowestSill(crossings, OutletLink{label[c],label[b]},
          Crossing{SillCrossed(level, c, z[b], b, onward[b]), out.cell_leaves_by[b]});
      }
    }
  }

  std::vector<Outlet<float>> outlets;
  outlets.reserve(crossings.size());
  for(const auto &[link, crossing]: crossings)
    outlets.emplace_back(link.from, link.to, crossing.sill);
  ConstructHierarchy(deps, outlets);

  //Every depression must have found its way out. On a raster with an ocean each does. A
  //piece of a network that is joined to no ocean cell and has no exit has none, and its
  //lake would have no sill and no volume.
  for(std::size_t d=1;d<deps.size();d++)
    if(deps[d].out_cell==NO_VALUE)
      throw std::runtime_error("depression hierarchy: water at cell "+std::to_string(deps[d].pit_cell)
        +" can reach neither an ocean cell nor an exit");

  //HOW THE SPILL OF A DEPRESSION LEAVES, for those that spill to the outside and not into
  //another. It is read from the crossing that ConstructHierarchy took: of all those that
  //lead outside from the depression's leaves, the first.
  std::vector<const Crossing*> taken(deps.size(), nullptr);
  for(const auto &[link, crossing]: crossings){
    if(link.to!=OCEAN)
      continue;
    auto d = link.from;
    while(!deps[d].ocean_parent)
      d = deps[d].parent;
    if(deps[d].parent==OCEAN && (taken[d]==nullptr || crossing<*taken[d]))
      taken[d] = &crossing;
  }
  out.spill_leaves_by.assign(deps.size(), NO_EXIT);
  for(std::size_t d=1;d<deps.size();d++)
    if(taken[d]!=nullptr)
      out.spill_leaves_by[d] = taken[d]->leaves_by;

  CalculateNetworkVolumes(net, out);
  return out;
}

}
