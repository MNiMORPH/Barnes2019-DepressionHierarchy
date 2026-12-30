#pragma once

#include "radix_heap.hpp"
#include "DisjointDenseIntSet.hpp"
#include "filling_order.hpp"
#include "flood_order.hpp"
#include "sill.hpp"

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/grid_cell.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/math.hpp>
#include <richdem/common/progress_bar.hpp>
#include <richdem/common/timer.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace richdem::dephier {

//We use a 32-bit integer for labeling depressions. This allows for a maximum of
//2,147,483,647 depressions. This should be enough for most practical purposes.
typedef uint32_t dh_label_t;
typedef uint32_t flat_c_idx;

//Some special valuess
const dh_label_t NO_PARENT = std::numeric_limits<dh_label_t>::max();
const dh_label_t NO_VALUE  = std::numeric_limits<dh_label_t>::max();

//This class holds information about a depression. Its pit cell and outlet cell
//(in flat-index form) as well as the elevations of these cells. It also notes                                                   //what is flat-index form?
//the depression's parent. The parent of the depression is the outlet through
//which it must flow in order to reach the ocean. If a depression has more than
//one outlet at the same level one of them is arbitrarily chosen; hopefully this                                                  //so, everything should have a parent except for the ocean, right?
//happens only rarely in natural environments.
template<class elev_t>
struct Depression {
  //Flat index of the pit cell, the lowest cell in the depression. If more than
  //one cell shares this lowest elevation, then one is arbitrarily chosen.
  flat_c_idx pit_cell = NO_VALUE;
  //Flat index of the outlet cell. If more than one outlet cell shares the lowest
  //outlet elevation, the one with the lowest ground beyond it is chosen, and of those
  //the LOWEST-index one (sill.hpp) -- a traversal-order-independent tie-break, so the
  //hierarchy is identical serially or over tiles.
  flat_c_idx out_cell = NO_VALUE;
  //Parent depression. If both this depression and its neighbour fill up, this
  //parent depression is the one which will contain the overflow.
  dh_label_t parent   = NO_PARENT;
  //Outlet depression. The metadepression into which this one overflows. Usually
  //its neighbour depression, but sometimes the ocean.
  dh_label_t odep     = NO_VALUE;
  //When a metadepression overflows it does so into the metadepression indicated
  //by `odep`. However, odep must flood from the bottom up. Therefore, we keep
  //track of the `geolink`, which indicates what leaf depression the overflow is
  //initially routed into.
  dh_label_t geolink  = NO_VALUE;
  //Elevation of the pit cell. Since the pit cell has the lowest elevation of
  //any cell in the depression, we initialize this to infinity.
  elev_t  pit_elev = std::numeric_limits<elev_t>::infinity();
  //Elevation of the outlet cell. Since the outlet cell has the lowest elevation
  //of any path leading from a depression, we initialize this to infinity.
  elev_t  out_elev = std::numeric_limits<elev_t>::infinity();
  //The depressions form a binary tree. Each depression has two child
  //depressions: one left and one right.
  dh_label_t lchild = NO_VALUE;
  dh_label_t rchild = NO_VALUE;
  //Indicates whether the parent link is to either the ocean or a depression
  //that links to the ocean
  bool ocean_parent = false;
  //Indicates depressions which link to the ocean through this depression, but
  //are not subdepressions. That is, these ocean-linked depressions may be at
  //the top of high cliffs and spilling into this depression.
  std::vector<dh_label_t> ocean_linked;
  //the label of the depression, for calling it up again
  dh_label_t dep_label = 0;
  //Number of cells contained within the depression and its children
  uint32_t cell_count = 0;
  //Total of elevations within the depression, used in the WLE. Because I think I need to start adding up total elevations before I know the outlet of the depression.
  //double dep_sum_elevations = 0;
  //Volume of the depression and its children. Used in the Water Level Equation (see below).
  double   dep_vol    = 0;
  //The water in a depression is not kept here: the hierarchy describes the ground
  //alone, and is the same for every state of the water. A model that fills
  //depressions keeps its water in a record derived from this one, or in an array
  //of its own with one number for each depression. (`water_vol` was here through
  //version 1.0.)

  //Total elevation of cells contained with the depression and its children
  double total_elevation = 0;
};



//A key part of the algorithm is keeping track of the outlets which connect
//depressions. While each depression has only one outlet, a depression may have
//many inlets. All of the outlets and inlets taken together form a graph which
//we can traverse to determine which way water flows. This class keeps track of
//which cell links two depressions, as well as the elevation of that cell.

//The OutletLink is used as a key for a hashtable which stores information about
//the outlets. It has a direction: water crosses from one depression to the other. The
//lowest way from A to B and the lowest way from B to A are at one elevation, but among
//ways at that elevation the choice depends on what lies beyond (sill.hpp).
struct OutletLink {
  dh_label_t from;
  dh_label_t to;
  bool operator==(const OutletLink &o) const {
    return from==o.from && to==o.to;
  }
};

//The outlet class stores, again, the depressions being linked as well as
//information about the link
template<class elev_t>
struct Outlet {
  dh_label_t from;                //Depression that the water leaves. Never the ocean.
  dh_label_t to;                  //Depression that it comes to
  //The cell at which it crosses, its elevation, and the ground beyond
  Sill<elev_t,flat_c_idx> sill;

  //The only constructor: an outlet without its sill has no place in the order that
  //builds the hierarchy.
  Outlet(dh_label_t from0, dh_label_t to0, const Sill<elev_t,flat_c_idx> &sill0) : from(from0), to(to0), sill(sill0) {}

  //Determines whether one outlet is the same as another. Note that we do not
  //check elevation for this! This is because we'll be using this operator to
  //determine if we've already found an outlet for a depression. We'll look at
  //outlets from lowest to highest, so if an outlet already exists for a
  //depression, it is that depression's lowest outlet.
  bool operator==(const Outlet &o) const {                                                                                              //so beyond just checking, is this somehow preventing it from being recorded if one already exists? How does this work?
    //Outlets are the same if they link the same two depressions in the same
    //direction.
    return from==o.from && to==o.to;
  }
};

//A choice of ConstructHierarchy that the ground left open, so that position made it (sill.hpp).
//Only choices that lead to different leaf depressions are recorded: of two equal sills into
//the same one, position still picks the cell, and nothing else depends on it.
template<class elev_t>
struct ChoiceByPosition {
  enum class Of {
    WAY_OUT, //Where the full depression `dep` spills: over `taken`, and `other` was as good
    MERGER   //Three or more full depressions spill into each other in a ring. The one that
             //spills over `taken` (`dep`) merged first, and the one with `other` could have.
  };
  Of             of;
  dh_label_t     dep;
  Outlet<elev_t> taken;
  Outlet<elev_t> other;
};



//We'll initially keep track of outlets using a hash table. Hash tables require
//that every item they contain be reducible to a numerical "key". We provide
//such a key for outlets here.
template<class elev_t>
struct OutletHash {
  std::size_t operator()(const OutletLink &out) const {
    //The two directions between a pair of depressions are two links, so our hash
    //function doesn't need to be symmetric.

    //Boost hash combine function: https://stackoverflow.com/q/35985960/752843
    return out.from^(out.to + 0x9e3779b9 + (out.from << 6) + (out.from >> 2));
  }
};



//The regular mod function allows negative numbers to stay negative. This mod
//function wraps negative numbers around. For instance, if a=-1 and n=100, then
//the result is 99.
inline int ModFloor(int a, int n) {
  return ((a % n) + n) % n;
}


template<class elev_t>
using PriorityQueue = radix_heap::pair_radix_heap<elev_t,FloodPlace<elev_t>>;
// using PriorityQueue = GridCellZk_high_pq<elev_t> pq;


//Cell is not part of a depression
const dh_label_t NO_DEP = std::numeric_limits<dh_label_t>::max();
//Cell is part of the ocean and a place from which we begin searching for
//depressions.
const dh_label_t OCEAN  = 0;
//Cell drains off a tile edge in a distributed build: a provisional exterior
//("BOUNDARY") that seeds and spreads like the ocean during the flood but is NOT a
//terminal sink -- the stitch reconciles it across tiles (PARALLEL_DEPHIER_PLAN.md).
//Reserved just below the NO_DEP/NO_VALUE sentinel so it disturbs neither OCEAN nor
//the depression numbering. A serial run's input contains no BOUNDARY cells, so
//serial output is unchanged.
const dh_label_t BOUNDARY = std::numeric_limits<dh_label_t>::max() - 1;

template<typename elev_t>
using DepressionHierarchy = std::vector<Depression<elev_t>>;

//WHICH DEPRESSION HOLDS A CELL: the smallest one that contains the cell's leaf and whose sill
//is not below the cell. That is where the cell goes under water, and what the volumes count
//it in. None holds a cell that stands above every sill on its way up: then the answer is OCEAN.
//
//The way up is from a depression to the one that it merges into. A depression that spills
//toward the ocean ends it: those that it spills through do not hold it, and each of them
//found the ocean at or below its sill, so none could hold the cell either.
//
//Sills do not fall on the way up, so the holder is found by skipping: each depression has
//a second pointer, far up, placed so that any search takes a number of steps that grows
//with the logarithm of the depth (Myers 1983, "An applicative random-access stack"). One
//step at a time, a cell on high ground took a step for every depression above it, and on
//a map of 100 million cells the volumes took five times as long as the flood.
template<class elev_t>
class HolderOfCell {
 public:
  //`parent[d]`: the depression that d merges into, or OCEAN where it spills toward the
  //ocean; parent[OCEAN] is not read. A parent has a higher number than its children, as
  //ConstructHierarchy numbers them. `sill[d]`: its outlet elevation.
  HolderOfCell(std::vector<dh_label_t> parent, std::vector<elev_t> sill)
    : parent_(std::move(parent)), sill_(std::move(sill)), jump_(parent_.size(), OCEAN)
  {
    if(parent_.size()!=sill_.size())
      throw std::runtime_error("HolderOfCell: a parent and a sill are needed for each depression");
    std::vector<uint32_t> depth(parent_.size(), 0);
    if(!parent_.empty())
      parent_[OCEAN] = OCEAN;
    for(std::size_t d=parent_.size(); d-->1;){
      const auto p = parent_[d];
      if(p!=OCEAN && (p<=d || p>=parent_.size()))
        throw std::runtime_error("HolderOfCell: a depression has a lower number than one that it holds");
      depth[d] = depth[p]+1;
      const auto far = jump_[p];
      jump_[d] = depth[p]-depth[far]==depth[far]-depth[jump_[far]] ? jump_[far] : p;
    }
  }

  template<class dep_t>
  explicit HolderOfCell(const std::vector<dep_t> &deps) : HolderOfCell(parents_of(deps), sills_of(deps)) {}

  //The holder of a cell at `elevation` whose leaf depression is `leaf`, or OCEAN
  dh_label_t operator()(dh_label_t leaf, const elev_t elevation) const {
    while(leaf!=OCEAN && elevation>sill_[leaf]){
      const auto far = jump_[leaf];
      leaf = far!=OCEAN && elevation>sill_[far] ? far : parent_[leaf];
    }
    return leaf;
  }

 private:
  std::vector<dh_label_t> parent_;
  std::vector<elev_t>     sill_;
  std::vector<dh_label_t> jump_;

  template<class dep_t>
  static std::vector<dh_label_t> parents_of(const std::vector<dep_t> &deps){
    std::vector<dh_label_t> parent(deps.size(), OCEAN);
    for(std::size_t d=1;d<deps.size();d++)
      parent[d] = deps[d].ocean_parent || deps[d].parent==NO_PARENT ? OCEAN : deps[d].parent;
    return parent;
  }
  template<class dep_t>
  static std::vector<elev_t> sills_of(const std::vector<dep_t> &deps){
    std::vector<elev_t> sill(deps.size());
    for(std::size_t d=0;d<deps.size();d++)
      sill[d] = deps[d].out_elev;
    return sill;
  }
};

template<class elev_t>
void CalculateMarginalVolumes(DepressionHierarchy<elev_t> &deps, const Array2D<elev_t> &dem, const Array2D<dh_label_t> &label);

template<class elev_t>
void CalculateTotalVolumes(DepressionHierarchy<elev_t> &deps);



template<class elev_t>
std::ostream& operator<<(std::ostream &out, const DepressionHierarchy<elev_t> &deps){
  std::vector<int> child_count;
  std::vector<size_t> stack;

  const std::function<void(const size_t root, const size_t depth)> print_helper = [&](const size_t root, const size_t depth) -> void {
    const auto &dep = deps.at(root);
    stack.push_back(root);
    child_count.push_back( (dep.lchild!=NO_VALUE) + (dep.rchild!=NO_VALUE) + dep.ocean_linked.size() );

    for(int i=0;i<depth;i++){
      if(child_count.at(i)>1 && i==depth-1)
        out<<(dep.ocean_parent?"╠═":"├─");
      else if(child_count.at(i)==1 && i==depth-1)
        out<<(dep.ocean_parent?"╚═":"└─");
      else if(child_count.at(i)>2)
        out<<"║ ";
      else if(child_count.at(i)>1)
        out<<"│ ";
      else
        out<<"  ";
    }

    out<<"Id="<<root
       <<", dep_vol="<<dep.dep_vol
       <<", pit_cell="<<dep.pit_cell
       <<", out_cell="<<dep.out_cell
       <<", out_elev="<<dep.out_elev
       <<", parent="<<dep.parent
       <<", odep="<<dep.odep
       <<"\n";

    if(dep.lchild!=NO_VALUE) { print_helper(dep.lchild,depth+1); child_count.back()--; }
    if(dep.rchild!=NO_VALUE) { print_helper(dep.rchild,depth+1); child_count.back()--; }
    for(const auto &x: dep.ocean_linked){
      print_helper(x,depth+1);
      child_count.back()--;
    }
    stack.pop_back();
    child_count.pop_back();
  };

  print_helper(0, 0);

  return out;
}



//Calculate the hierarchy of depressions. Takes as input a digital elevation
//model and a set of labels. The labels should have `OCEAN` for cells
//representing the "ocean" (the place to which depressions drain) and `NO_DEP`
//for all other cells.
//
//@param  dem   - 2D array of elevations. May be in any data format.
//
//@return label - A label indiciate which depression the cell belongs to.
//                The indicated label is always the leaf of the depression
//                hierarchy, or the OCEAN.
//
//        flowdirs - A value [0,7] indicated which direction water from the cell
//                   flows in order to go "downhill". All cells have a flow
//                   direction (even flats) except for pit cells.
//The grid-reading front of the build, in ONE priority-flood pass: seed the flood from
//ocean cells (paper phase A, §3.1) and pit cells (phase B, §3.2), then grow the leaf
//depressions and discover the lowest outlet between each adjacent pair (phase C, §3.3).
//The paper's A/B/C are three facets of this single pass over shared state (the PQ, the
//outlet database, label/flowdirs/depressions), not separable stages -- hence one
//function; the phase letters are marked inline below where each applies.
//Exposed separately (PARALLEL_DEPHIER_PLAN.md) so a distributed build can run it
//per tile and reconcile outlets across tiles before the grid-free hierarchy
//assembly. `depressions` and `outlets` are outputs and must be empty on entry;
//`outlets` is left UNSORTED (the assembly phase sorts it).
//`permit_without_baselevel_seed` (default false): normally a tile with no exterior
//(OCEAN/BOUNDARY) cell has no base-level seed and is an error. A distributed caller
//passes true for a bowl-interior tile -- the interior of a closed bowl whose rim lies
//in a neighbour tile -- which legitimately has only pit seeds. The flood then runs
//pit-only and the tile's top depression comes out "open" (no OCEAN-endpoint outlet);
//the caller supplies the missing outlet afterwards, across the seam or by adopting the
//open root under a virtual base level. See ENHANCEMENTS.md ENH-2/ENH-3.
template<class elev_t, Topology topo>
void FloodAndAssignDepressions(
  const Array2D<elev_t>       &dem,
  Array2D<dh_label_t>         &label,
  Array2D<int8_t>             &flowdirs,
  DepressionHierarchy<elev_t> &depressions,
  std::vector<Outlet<elev_t>> &outlets,
  const bool                   permit_without_baselevel_seed = false
){
  ProgressBar progress;
  Timer timer_dephier;
  timer_dephier.start();

  RDLOG_ALG_NAME<<"DepressionHierarchy";

  //A D4 or D8 topology can be used.
  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto dinverse = get_dinverse_for_topology<topo>();
  constexpr auto neighbours = get_nmax_for_topology<topo>();

  //Depressions are identified by a number [0,*). The ocean is always
  //"depression" 0. `depressions` is an output parameter (empty on entry).

  //This keeps track of the outlets we find. Each pair of depressions can only
  //be linked once and the lowest link found between them is the one which is
  //retained.
  typedef std::unordered_map<OutletLink, Sill<elev_t,flat_c_idx>, OutletHash<elev_t>> outletdb_t;
  outletdb_t outlet_database;

  //Places to seed depression growth from. These vectors are used to make the
  //search for seeds parallel, yet deterministic.
  std::vector<flat_c_idx> ocean_seeds;
  std::vector<flat_c_idx> land_seeds;
  //Reduce reallocations by assuming 2.5% of the map is seeds
  ocean_seeds.reserve(dem.width()*dem.height()/40);
  land_seeds.reserve(dem.width()*dem.height()/40);

  #pragma omp declare reduction(merge : std::vector<flat_c_idx> : omp_out.insert(omp_out.end(), omp_in.begin(), omp_in.end()))

  // ---- Phase A (paper §3.1): ocean identification -- seed the flood from ocean cells ----
  RDLOG_PROGRESS<<"p Adding ocean cells to priority-queue...";
  //We assume the user has already specified a few ocean cells from which to
  //begin looking for depressions. We add all of these ocean cells to the
  //priority queue now.
  //Exterior cells -- the ocean (a terminal sink) and, in a distributed build,
  //BOUNDARY (a provisional tile-edge sink) -- seed the flood. We add an exterior
  //cell to the priority queue if it borders an interior (NO_DEP) cell, i.e. it is
  //on the flood front. A serial run has no BOUNDARY cells, so this is exactly the
  //original ocean-seeding.
  //An elevation that is not a number has no place in the order of the flood. Such cells are
  //counted here and refused below, as a network's are (network_hierarchy.hpp). Only the cells
  //that the flood reads count: land, and exterior cells beside it.
  uint64_t exterior_cells = 0;
  uint64_t not_numbers    = 0;
  uint64_t bad_labels     = 0;   //Counted too, and refused after the loop: an exception must not leave a parallel loop
  #pragma omp parallel for collapse(2) reduction(+:exterior_cells,not_numbers,bad_labels) reduction(merge:ocean_seeds)
  for(int y=0;y<dem.height();y++)
  for(int x=0;x<dem.width();x++){
    //No cell has a receiver yet. The flood gives one to each cell that it climbs to; pits
    //and exterior cells keep none.
    flowdirs(x,y) = NO_FLOW;

    const auto l = label(x,y);
    if(l==NO_DEP)                  //Interior cell: seeded later as a pit if it can't drain
      continue;
    if(l!=OCEAN && l!=BOUNDARY){   //Only NO_DEP, OCEAN, and BOUNDARY are permitted
      bad_labels++;
      continue;
    }

    //Add the exterior cell to the PQ if it borders an interior (NO_DEP) cell
    bool borders_interior = false;
    for(int n=1;n<=neighbours;n++){
      if(label.in_grid(x+dx[n],y+dy[n]) && label(x+dx[n],y+dy[n])==NO_DEP){
        borders_interior = true;
        break;
      }
    }
    if(borders_interior){
      ocean_seeds.emplace_back(dem.xy_to_i(x,y));
      exterior_cells++;
      not_numbers += dem(x,y)!=dem(x,y);
    }
  }

  if(bad_labels>0)
    throw std::runtime_error("Label array given to GetDepressionHierarchy must contain only NO_DEP, OCEAN, and BOUNDARY labels!");

  //No exterior (ocean/BOUNDARY) cell means no base-level seed. This is an error unless the
  //caller has opted into a pit-only flood for a bowl-interior tile (see the parameter note).
  //The flood below still runs -- it is driven by the pit seeds found next -- and the top
  //depression is left open for the caller to close.
  if(exterior_cells==0 && !permit_without_baselevel_seed){
    throw std::runtime_error("No OCEAN or BOUNDARY cells found, could not make a DepressionHierarchy!");
  }

  //The 0th depression is the ocean. We add it to the list of depressions now
  //that we're sure there is an ocean!
  { //Use a little scope to avoid having `oceandep` linger around
    auto &oceandep    = depressions.emplace_back();
    //The ocean is deep
    oceandep.pit_elev = -std::numeric_limits<elev_t>::infinity();
    //It's so deep we can't find its bottom
    oceandep.pit_cell = NO_VALUE;
    oceandep.dep_label = 0;
  }


  RDLOG_PROGRESS<<"p Finding pit cells...";

  // ---- Phase B (paper §3.2): pit-cell identification -- seed the flood from interior minima ----
  //Here we find the pit cells of internally-draining regions. We define these
  //to be cells without any downstream neighbours. Note that this means we will
  //identify all flat cells as being pit cells. For DEMs with many flat cells,
  //this will bloat the priortiy queue slightly. If your DEM includes extensive,
  //predictably located flat regions, you may wish to add these in some special
  //way. Alternatively, you could use Barnes (2014, "An Efficient Assignment of
  //Drainage Direction Over Flat Surfaces") as a way of reducing the number of
  //flat cells. Regardless, the algorithm will deal gracefully with the flats it
  //finds and this shouldn't slow things down too much!
  int pit_cell_count = 0;
  progress.start(dem.size());
  #pragma omp parallel for collapse(2) reduction(+:pit_cell_count,not_numbers) reduction(merge:land_seeds)
  for(int y=0;y<dem.height();y++)  //Look at all the cells
  for(int x=0;x<dem.width() ;x++){ //Yes, all of them
    ++progress;
    if(label(x,y)==OCEAN || label(x,y)==BOUNDARY)  //Exterior: already in priority queue
      continue;
    const auto my_elev = dem(x,y); //Focal cell's elevation
    not_numbers += my_elev!=my_elev;
    bool has_lower     = false;    //Pretend we have no lower neighbours
    for(int n=1;n<=neighbours;n++){ //Check out our neighbours
      //Use offset to get neighbour x coordinate, wrapping as needed
      // const int nx = ModFloor(x+dx[n],dem.width());
      const int nx = x+dx[n];
      //Use offset to get neighbour y coordinate
      const int ny = y+dy[n];
      if(!dem.in_grid(nx,ny))  //Is cell outside grid (too far North/South)?
        continue;             //Yup: skip it.
      if(dem(nx,ny)<my_elev){ //Is this neighbour lower than focal cell?
        has_lower = true;     //Make a note of it
        break;                //Don't need to look at additional neighbours
      }
    }
    if(!has_lower){           //The cell can't drain, so it is a pit cell
      land_seeds.emplace_back(dem.xy_to_i(x,y));
      pit_cell_count++;       //Add to pit cell count. Parallel safe because of reduction.
    }
  }
  progress.stop();
  RDLOG_TIME_USE<<"t Pit cells found in = "<<progress.time_it_took()<<" s";

  if(not_numbers>0)
    throw std::runtime_error("The elevation is not a number (NaN) in "+std::to_string(not_numbers)+" cell(s), could not make a DepressionHierarchy!");

  //Since the above runs in parallel, the ordering of the seed cells is
  //nondeterministic. Let's fix that. Of equals the queue takes the lowest cell number
  //first, from the end of a list that it sorts (radix_heap.hpp). Adding the highest
  //first leaves it little to sort.
  std::sort(ocean_seeds.begin(), ocean_seeds.end(), std::greater<>());
  std::sort(land_seeds.begin(), land_seeds.end(), std::greater<>());

  //The priority queue ensures that cells are visited in order from lowest to
  //highest. If two or more cells are of equal elevation then the one reached
  //from the lowest ground is returned from the queue first, and pits that nothing
  //has reached come last (flood_order.hpp). This ensures that a flat which the flood
  //has reached is claimed whole before any of its cells can start a depression, and
  //that a single depression gets all the cells within a flat area that nothing has
  //reached.
  using Place = FloodPlace<elev_t>;
  PriorityQueue<elev_t> pq;

  //The elevation of the first lower ground that each labeled cell's water comes to. All
  //cells of a flat have the same. A cell that keeps its water has its own elevation.
  std::vector<elev_t> onward(dem.size());
  for(flat_c_idx i=0;i<onward.size();i++)
    onward[i] = dem(i);

  //Add all the seed cells to the PQ
  for(const auto &x: ocean_seeds)
    pq.emplace(dem(x), Place::ocean_cell(x, dem(x)));
  ocean_seeds.clear();
  ocean_seeds.shrink_to_fit();

  for(const auto &x: land_seeds)
    pq.emplace(dem(x), Place::unreached_pit(x, dem(x)));
  land_seeds.clear();
  land_seeds.shrink_to_fit();

  //The priority queue now contains all of the ocean cells as well as all of the
  //pit cells. We will now proceed through the cells by always pulling the cell
  //of lowest elevation from the priority queue. This ensures that, when we find
  //an outlet between two depressions, it is always the lowest outlet linking
  //them.

  //Once two depressions meet, they do not battle for dominance. Rather, we
  //build an invisible, and solely conceptual, wall between them. Each
  //depression continues to grow, by encompassing cells which have not yet been
  //assigned to a depression, until it is surrounded by other depressions on all
  //sides. The depression then contains its pit cell, its outlet, every cell
  //below its outlet, and possibly many cells above its outlet which ultimately
  //drain into its pit cell. (Though note that if the depression has a flat
  //bottom the pit cell is chosen arbitrarily as one of the flat cells.) Later,
  //when we construct the depression hierarchy, we will separate the cells above
  //a depression's outlet into new meta-depressions.

  //In the following we'll temporarily relax our definition of an outlet to mean
  //"the lowest connection between two depressions" rather than "the lowest
  //connection out of a depression". This means depressions may have outlets at
  //many elevations. Later on we'll fix this and some of those outlets will
  //become inlets or the outlets of meta-depressions.

  //The hash table of outlets will dynamically resize as we add elements to it.
  //However, this slows things down a bit. Therefore, we presize the hash set to
  //be equal to be 3x the number of pit cells plus the ocean cell. 3 is just a
  //guess as to how many neighbouring depressions each depression will have. If
  //we get this value too small we lose a little speed due to rehashing. If we
  //get this value too large then we waste space. If we get this value far too
  //large then we run out of RAM.
  outlet_database.reserve(3*(pit_cell_count+1));

  //Visit cells in order of elevation from lowest to highest. If two or more
  //cells are of the same elevation then we visit them in the order of
  //flood_order.hpp.

  // ---- Phase C (paper §3.3): depression assignment -- the priority-flood proper: label cells to
  //      leaf depressions and record the lowest outlet between each adjacent depression pair ----
  RDLOG_PROGRESS<<"p Searching for outlets...";

  progress.start(dem.size());
  while(!pq.empty()){
    ++progress;

    const auto ci    = pq.top_value().cell; //Copy cell with lowest elevation from priority queue
    const auto celev = pq.top_key();       //Elevation of focal cell
    pq.pop();                              //Remove the copied cell from the priority queue
    auto clabel = label(ci);               //Nominal label of cell
    const int cx = static_cast<int>(ci%dem.width());   //Its column and row. Not by iToxy, whose form
    const int cy = static_cast<int>(ci/dem.width());   //differs between versions of RichDEM.

    if(clabel==OCEAN){
      //This cell is an ocean cell or a cell that flows into the ocean without
      //encountering any depressions on the way. Upon encountering it we do not
      //need to do anything special.
    } else if(clabel==NO_DEP){
      //Since cells label their neighbours and ocean cells are labeled in the
      //initialization, the only way to get to a cell that is still labeled as
      //not being part of a depression is if that cell were added as a pit cell.
      //For each pit cell we find, we make a new depression and label it
      //accordingly. Not all the pit cells originally added will form new
      //depressions as flat cells will relabel their neighbours and the first
      //cell found in a flat determines the label for the entirety of that flat.
      clabel            = depressions.size();         //In a 0-based indexing system, size is equal to the id of the next flat
      auto &newdep      = depressions.emplace_back(); //Add the next flat (increases size by 1)
      newdep.pit_cell   = dem.xy_to_i(cx,cy);           //Make a note of the pit cell's location
      newdep.pit_elev   = celev;                      //Make a note of the pit cell's elevation
      newdep.dep_label  = clabel;                     //I am storing the label in the object so that I can find it later and call up the number of cells and volume (better way of doing this?) -- I have since realised I can use the index in the depressions array. So perhaps the label is no longer needed?
      label(ci)         = clabel;                     //Update cell with new label
    } else {

      //Cell has already been assigned to a depression. In this case, one of two
      //things is true. (1) This cell is on the frontier of our search, in which
      //case the cell has neighbours which have not yet been seen. (2) This cell
      //was part of a flat which has previously been processed by a wavefront
      //beginning at some other cell. In this case, all of this cell's
      //neighbours will have already been seen and added to the priority queue.
      //However, it is harmless to check on them again.
    }

    //TODO: Update the appropriate depression's cell_count and dep_vol variables                        I did this in the else if above, and then in the if and the else below. I add a cell to the count whenever it is added to the depression and add its elevation to the total elevations.
    //here.                                                                                             Then I calculate the total volume only when we find an outlet (Good way to test this? Print values of volumes only of those that make the outlet queue? I get some negative values sometimes so I may have done something wrong, but what if it's an 'outlet' at the highest point of the depression?)

    //Consider the cell's neighbours
    for(int n=1;n<=neighbours;n++){
      // const int nx = ModFloor(cx+dx[n],dem.width()); //Get neighbour's x-coordinate using an offset and wrapping
      const int nx = cx + dx[n];                      //Get neighbour's y-coordinate using an offset
      const int ny = cy + dy[n];                      //Get neighbour's y-coordinate using an offset
      if(!dem.in_grid(nx,ny))                          //Is this cell in the grid?
        continue;                                     //Nope: out of bounds.
      const auto ni     = dem.xy_to_i(nx,ny);           //Flat index of neighbour
      const auto nlabel = label(ni);                  //Label of neighbour

      if(nlabel==NO_DEP){                             //Neighbour has not been visited yet
        label(ni) = clabel;                           //Give the neighbour my label
        pq.emplace(dem(ni), Place::reached(ni, celev)); //Add the neighbour to the priority queue
        flowdirs(nx,ny) = dinverse[n];                //Neighbour flows in the direction of this cell
        onward[ni] = celev<dem(ni) ? celev : onward[ci]; //On a flat it runs on to where this cell's water does
      } else if (nlabel==clabel) {
        //Skip because we are not interested in ourself. That would be vain.
        //Note that this case will come up frequently as we traverse flats since
        //the first cell to be visited in a flat labels all the cells in the
        //flat like itself. All of the other cells in the flat will come off of
        //the priority queue later and, in looking at their neighbours, reach
        //this point.
      } else {
        //We've found a neighbouring depression!

        //Determine whether the focal cell or this neighbour is the outlet of
        //the depression. The outlet is the higher of the two.
        //The water of the focal cell's depression crosses to the neighbour. The other
        //direction is seen when the neighbour is the focal cell: two cells that touch and
        //differ in label were both labeled before either could claim the other, and every
        //labeled cell that borders another label is taken from the queue.

        //Water that has reached the ocean goes no further.
        if(clabel==OCEAN)
          continue;

        const auto sill = SillCrossed<elev_t,flat_c_idx>(celev, ci, dem(ni), ni, onward[ni]);

        //We've found an outlet between two depressions. Now we need to
        //determine if it is the lowest outlet between the two.

        //Even though we pull cells off of the priority queue in order of
        //increasing elevation, we can still add a link between depressions that
        //is not as low as it could be. This can happen at saddle points, for
        //instance, consider the cells A-H and their corresponding elevations.
        //Cells in parantheses are in a neighbouring depression
        //     (B) (C) (D)   (256) (197) (329)
        //      A   X   E     228    X    319
        //      H   G   F     255   184   254

        //In this case we are at Cell X. Cells B, C, and D have previously been
        //added. Cell G has added X and X has just been popped. X considers its
        //neighbours in order from A to H. It finds B, at elevation 256, and
        //makes a note that its depression links with B's depression. It then
        //sees Cell C, which is in the same depression as B, and has to update
        //the outlet information between the two depressions.

        //Keep the lowest outlet, by the order in sill.hpp. The tie-break is
        //deliberate: without it the kept out_cell is whichever equal-elevation connection the flood reached
        //FIRST (pop order), which depends on traversal order and so is not reproducible across a tiled /
        //distributed build. The order of the sills is a function
        //of the DEM and the partition, independent of how the domain is swept -- so the depression
        //hierarchy is identical whether built serially or over tiles. (ConstructHierarchy then sorts by the same
        //order, so this choice propagates into the tree shape at tied outlets: see the sort comment below.)
        KeepLowestSill(outlet_database, OutletLink{clabel,nlabel}, sill);
      }

    }
  }
  progress.stop();
  RDLOG_TIME_USE<<"t Outlets found in = "<<progress.time_it_took()<<" s";

  //At this point every cell is associated with the label of a depression. Each
  //depression contains the cells lower than its outlet elevation as well as all
  //cells whose flow ultimately terminates somewhere within the depression. The
  //next order of business is to determine which depressions flow into which
  //other depressions. That is, we need to build a hierarchy of depressions.

  //Since outlets link two depressions, any time we have an outlet we can form a
  //meta-depression whose two children most both fill before the meta-depression
  //itself can spill. This meta-depression has an outlet which differs from
  //either of its children.

  //We can identify the cells belonging to a meta-depression as those which are
  //less than or equal to its outlet elevation, but greater than the elevation
  //of the outlet linking its two children.

  //Since each depression has one and only one parent and at most two children,
  //the depressions will form a binary tree.

  //In order to build the depression hierarchy, it is convenient to visit
  //outlets from lowest to highest.

  //Since the `unordered_set` is, well, unordered. We create a vector into which
  //we will move all of the outlets so we can sort them by elevation. Note that
  //this temporarily doubles the memory required by the program. TODO: Is there
  //a way to avoid this doubling?

  //Pre-size the vector to avoid expensive copy operations as we expand it
  outlets.reserve(outlet_database.size());

  //Copy the database into the vector
  for(const auto &o: outlet_database)
    outlets.emplace_back(o.first.from, o.first.to, o.second);

  //It's a little difficult to free memory, but this should do it by replacing
  //the outlet database with an empty database.
  outlet_database = outletdb_t();

  RDLOG_TIME_USE<<"t Time to find outlets = "<<timer_dephier.stop()<<" s";
}



//Hierarchy construction (paper phase D, §3.4): sort the outlets by elevation and sweep
//low->high, union-find merging leaf depressions into meta-depressions. Fully grid-free
//-- it reads only `depressions` and `outlets`, never the DEM or labels. In a distributed
//build this runs once, globally, on the union of all tiles' outlets plus the cross-tile
//outlets, on a single node (the tree is the one inherently global object). Consumes
//(sorts) `outlets` and assembles the tree in `depressions` in place; both are the outputs
//of FloodAndAssignDepressions. Volumes are a separate step (paper §6.4 depression
//statistics: CalculateMarginalVolumes then CalculateTotalVolumes), split out so the
//grid-reading marginal pass can be distributed while this assembly stays central. This
//function is the primitive both the central and distributed paths share; the central
//path bundles it with volumes as ConstructHierarchyAndVolumes.
//`dep_t` is Depression<elev_t> or a record derived from it, so that a caller that keeps
//more for each depression (area, cells, stored water) builds its own records with this
//same code, and no other caller carries the extra fields.
//`by_position`, if given, gets every choice here that position made. It changes nothing.
template<class elev_t, class dep_t>
void ConstructHierarchy(
  std::vector<dep_t>          &depressions,
  std::vector<Outlet<elev_t>> &outlets,
  std::vector<ChoiceByPosition<elev_t>> *by_position = nullptr
){
  static_assert(std::is_base_of_v<Depression<elev_t>, dep_t>, "ConstructHierarchy needs records derived from Depression");
  ProgressBar progress;
  Timer timer_dephier;
  timer_dephier.start();

  //Sort outlets in order from lowest to highest. Takes O(N log N) time. Ties are
  //broken by the order of the sills (sill.hpp): the ground beyond, then the cells at the
  //rim. These do not depend on how depressions are labeled or on the order in which
  //outlets were discovered, which differ between a serial and a distributed build. This is
  //what lets a distributed build reproduce the serial tree exactly.
  //
  //Outlets of different leaves into one and the same cell remain, equal in every key of
  //the sill. Between them the pit cell of the leaf decides, the lower number first. This
  //is the one place where a pit decides anything, and it does so in one rare case: when
  //three or more full depressions spill in a ring, the second of the two that merge goes
  //back over the first one's sill, into the leaf that the first one's outlet came from
  //(`geolink`). If two leaves of the first touch that rim cell alike, that leaf is the one
  //with the lower pit cell. Both leaves are in one depression that is already full.
  //
  //The label comes last, for leaves with one and the same pit cell, which no flood here
  //makes: a caller that gives its leaves no pit cells gets a tree that can depend, in that
  //rare case, on how it numbered them.
  std::sort(outlets.begin(), outlets.end(), [&](const Outlet<elev_t> &a, const Outlet<elev_t> &b){
    if(a.sill<b.sill) return true;
    if(b.sill<a.sill) return false;
    const auto pit_a = depressions[a.from].pit_cell, pit_b = depressions[b.from].pit_cell;
    if(pit_a!=pit_b) return pit_a<pit_b;
    return a.from<b.from;
  });

  //TODO: For debugging
  if(outlets.size()>0){
    for(unsigned int i=0;i<outlets.size()-1;i++)
      assert(outlets.at(i).sill.out_elev<=outlets.at(i+1).sill.out_elev);
  }

  //Now that we have the outlets in order, we'll visit them from lowest to
  //highest. Each outlet we find is the lowest way from one depression to
  //another. We join these depressions to make a meta-depression. The
  //problem is, once we've formed a meta-depression, there may still be many
  //outlets which believe they link to one of the child depressions.

  //To deal with this, we use a Disjoint-Set/Union-Find data structure. This
  //data structure, when passed a depression label as a query, returns the label
  //of the upper-most meta-depression in the chain of parent depressions
  //starting at the query label. The Disjoint-Set data structure has some nice
  //caching properties which, *roughly speaking*, ensure that all queries
  //execute in O(1) time.

  //Presize the DisjointDenseIntSet to twice the number of depressions. Since we
  //are building a binary tree the number of leaf nodes is about equal to the
  //number of non-leaf nodes. The data structure will expand dynamically as
  //needed.
  DisjointDenseIntSet djset(depressions.size());

  RDLOG_PROGRESS<<"p Constructing hierarchy from outlets...";

  //Visit outlets in order of elevation from lowest to highest, all those of one
  //elevation together. The water of each depression that is full at that elevation goes
  //over the first of ITS OWN outlets, in the order of the sort: the one with the lowest
  //ground beyond. So the order must not be used to choose between outlets of different
  //depressions. (Were A's best way out into C, and B's best way out into A with lower
  //ground beyond, then taking B's first would join A to B, and A's water would go to B.)
  //
  //We follow the water instead. From a full depression, go to the one that its first
  //outlet leads into, and on from there. This ends in one of two ways:
  //  * at the ocean, or at a depression that has found it. Then the depression we came
  //    from has found it too, and so has, in turn, each one before it.
  //  * at a depression we have already passed, so that the water of these depressions
  //    goes round among them. Two of them merge, and the meta-depression, which is as
  //    full as they are, has the outlets of both.
  //Almost always the elevation has only the two outlets, there and back, between one
  //pair.
  typedef uint32_t outlet_idx; //Place in `outlets`. Small, because there are several per outlet in a global tree.
  constexpr auto NONE = std::numeric_limits<outlet_idx>::max();
  if(outlets.size()>=NONE)
    throw std::runtime_error("Too many outlets for a 32-bit number, could not make a DepressionHierarchy!");

  //The outlets of each depression at the elevation at hand, as a skew heap with the first
  //on top. An outlet that leads to a depression now merged with its own is dropped when
  //it comes to the top.
  std::vector<outlet_idx> heap_left (outlets.size(), NONE);
  std::vector<outlet_idx> heap_right(outlets.size(), NONE);
  std::vector<outlet_idx> heap_top  (depressions.size(), NONE);
  const auto merge_heaps = [&](outlet_idx a, outlet_idx b) -> outlet_idx {
    outlet_idx top    = NONE;
    outlet_idx *place = &top;
    while(a!=NONE && b!=NONE){
      if(b<a)
        std::swap(a, b);
      *place = a;
      const auto rest = heap_right[a];
      heap_right[a]   = heap_left[a];
      place           = &heap_left[a];
      a               = rest;
    }
    *place = a!=NONE ? a : b;
    return top;
  };
  const auto first_outlet = [&](const dh_label_t dep) -> outlet_idx {
    auto &top = heap_top[dep];
    while(top!=NONE && djset.findSet(outlets[top].to)==dep)
      top = merge_heaps(heap_left[top], heap_right[top]);
    return top;
  };

  //Called when `dep` leaves by its first outlet, for good. Goes down its heap in order, as
  //far as the ground ties, to the first outlet that leads to another leaf.
  const auto note_way_out = [&](const dh_label_t dep, const outlet_idx first){
    if(by_position==nullptr)
      return;
    std::priority_queue<outlet_idx, std::vector<outlet_idx>, std::greater<>> next_ones;
    for(next_ones.push(first); !next_ones.empty();){
      const auto o = next_ones.top();
      next_ones.pop();
      if(!outlets[o].sill.ties_with(outlets[first].sill))
        return;
      if(outlets[o].to!=outlets[first].to && djset.findSet(outlets[o].to)!=dep){
        by_position->push_back({ChoiceByPosition<elev_t>::Of::WAY_OUT, dep, outlets[first], outlets[o]});
        return;
      }
      if(heap_left [o]!=NONE) next_ones.push(heap_left [o]);
      if(heap_right[o]!=NONE) next_ones.push(heap_right[o]);
    }
  };

  //The depressions we have passed, each with the outlet it leaves by, and where in the
  //path each of them is
  struct Step { dh_label_t dep; outlet_idx outlet; };
  std::vector<Step> path;
  std::vector<outlet_idx> place_in_path(depressions.size(), NONE);

  progress.start(outlets.size());
  for(outlet_idx level_begin=0, level_end=0; level_begin<outlets.size(); level_begin=level_end){
    for(; level_end<outlets.size() && outlets[level_end].sill.out_elev==outlets[level_begin].sill.out_elev; level_end++){
      ++progress;
      const auto dep = djset.findSet(outlets[level_end].from);
      if(dep!=OCEAN) //Water that has found the ocean over a lower sill never reaches this one
        heap_top[dep] = merge_heaps(heap_top[dep], level_end);
    }

    for(outlet_idx start=level_begin; start<level_end;){
      if(path.empty()){
        const auto dep = djset.findSet(outlets[start].from);
        if(dep==OCEAN || first_outlet(dep)==NONE){
          start++;        //Nothing is left to do for this depression at this elevation
          continue;
        }
        path.push_back({dep, NONE});
        place_in_path[dep] = 0;
      }

      auto &here  = path.back();
      here.outlet = first_outlet(here.dep);
      if(here.outlet==NONE)      //There must be the way back to the one before it
        throw std::runtime_error("An outlet leads from one depression to another with none leading back at the same elevation!");
      const auto next = djset.findSet(outlets[here.outlet].to);

      if(next!=OCEAN && place_in_path[next]==NONE){
        place_in_path[next] = path.size();
        path.push_back({next, NONE});
        continue;
      }

      if(next==OCEAN){
        const auto &outlet  = outlets[here.outlet];
        const auto depa_set = here.dep;
        const auto depb     = outlet.to;
        note_way_out(here.dep, here.outlet);
        place_in_path[here.dep] = NONE;
        path.pop_back();

        //We now have four values, the Depression A Label, the Depression B Label,
        //the Depression A MetaLabel, and the Depression B MetaLabel. We know that
        //the Depression B MetaLabel is OCEAN. Depression B Label is the label of
        //the actual depression this outlet links to, not the meta-depressions of
        //which it is a part. Depression A MetaLabel is the meta-depression that
        //has just found a path to the ocean via Depression B. Depression A Label
        //is some value we don't care about.

        //What we will do is link Depression A MetaLabel to Depression B.
        //Depression B ultimately terminates in the ocean, but the only way to get
        //there in real-life is to crawl into Depression B, not into its meta-
        //depression. At this point its meta-depression is the ocean, so crawling
        //into the meta-depression would form a direct link to the ocean, which is
        //not realistic.

        //Get a reference to Depression A MetaLabel.
        auto &dep = depressions.at(depa_set);

        //If this depression has already found the ocean then don't merge it
        //again. (TODO: Richard)
        // if(dep.out_cell==OCEAN)
          // continue;

        //Ensure we don't modify depressions that have already found their paths
        assert(dep.out_cell==NO_VALUE);
        assert(dep.odep==NO_VALUE);

        //Point this depression to the ocean through Depression B Label
        dep.parent       = depb;               //Set Depression Meta(A) parent
        dep.out_elev     = outlet.sill.out_elev;    //Set Depression Meta(A) outlet elevation
        dep.out_cell     = outlet.sill.out_cell;    //Set Depression Meta(A) outlet cell index
        dep.odep         = NO_VALUE;           //Since this is an ocean link, A has now overflow depression
        dep.ocean_parent = true;
        dep.geolink      = depb;               //Metadepression(A) overflows, geographically, into Depression B
        depressions.at(depb).ocean_linked.emplace_back(depa_set);
        djset.mergeAintoB(depa_set,OCEAN); //Make a note that Depression A MetaLabel has a path to the ocean
      } else {
        //None of the depressions from `next` to the end of the path has found the ocean, and
        //the water goes round among them. Of these, the one with the first outlet merges with
        //the one that it leads into. If there are only two, as there almost always are, each
        //leads into the other.
        const auto round_begin = place_in_path[next];
        auto a = round_begin;
        for(auto i=round_begin;i<path.size();i++)
          if(path[i].outlet<path[a].outlet)
            a = i;
        const auto b = a+1<path.size() ? a+1 : round_begin;

        note_way_out(path[a].dep, path[a].outlet);
        note_way_out(path[b].dep, path[b].outlet);
        if(by_position!=nullptr && path.size()-round_begin>2){
          auto second = b;
          for(auto i=round_begin;i<path.size();i++)
            if(i!=a && path[i].outlet<path[second].outlet)
              second = i;
          const auto &taken = outlets[path[a].outlet], &other = outlets[path[second].outlet];
          if(taken.sill.ties_with(other.sill))
            by_position->push_back({ChoiceByPosition<elev_t>::Of::MERGER, path[a].dep, taken, other});
        }

        auto depa_set = path[a].dep;                //Depression A MetaLabel
        auto depb_set = path[b].dep;                //Depression B MetaLabel
        auto outlet_a = outlets[path[a].outlet];    //A's own way into B
        auto outlet_b = outlets[path[b].outlet];    //B's own way into A
        if(djset.findSet(outlet_b.to)!=depa_set){   //B's water would go to a third one. Merged with A, it goes back over A's sill.
          outlet_b = outlet_a;
          std::swap(outlet_b.from, outlet_b.to);
        }

        for(auto i=round_begin;i<path.size();i++)
          place_in_path[path[i].dep] = NONE;
        path.resize(round_begin);

        //We merge the two depressions into a new depression. The one whose leaf at the sill
        //has the lower label is the left child.
        if(outlet_a.from>outlet_a.to){
          std::swap(depa_set, depb_set);
          std::swap(outlet_a, outlet_b);
        }
        auto &meta_a        = depressions.at(depa_set); //Reference to Depression A MetaLabel
        auto &meta_b        = depressions.at(depb_set); //Reference to Depression B MetaLabel

        //Ensure we haven't already given these depressions outlet information
        assert(meta_a.odep==NO_VALUE);
        assert(meta_b.odep==NO_VALUE);

        const auto newlabel = depressions.size();       //Label of A and B's new parent depression
        meta_a.parent   = newlabel;        //Set Meta(A)'s parent to be the new meta-depression
        meta_b.parent   = newlabel;        //Set Meta(B)'s parent to be the new meta-depression
        meta_a.out_cell = outlet_a.sill.out_cell; //Note that this is Meta(A)'s outlet
        meta_b.out_cell = outlet_b.sill.out_cell; //Note that this is Meta(B)'s outlet
        meta_a.out_elev = outlet_a.sill.out_elev; //Note that this is Meta(A)'s outlet's elevation
        meta_b.out_elev = outlet_b.sill.out_elev; //Note that this is Meta(B)'s outlet's elevation
        meta_a.odep     = depb_set;        //Note that Meta(A) overflows, logically, into Meta(B)
        meta_b.odep     = depa_set;        //Note that Meta(B) overflows, logically, into Meta(A)
        meta_a.geolink  = outlet_a.to;     //Meta(A) overflows, geographically, into B
        meta_b.geolink  = outlet_b.to;     //Meta(B) overflows, geographically, into A

        //Be sure that this happens AFTER we are done using the `meta_a` and `meta_b`
        //references since they will be invalidated if `depressions` has to
        //resize!
        const auto depa_pitcell_temp = meta_a.pit_cell;

        auto &newdep     = depressions.emplace_back();                                                                       //is it right to create a new depression for the metadepression like this?
        newdep.lchild    = depa_set;
        newdep.rchild    = depb_set;
        newdep.dep_label = newlabel;
        newdep.pit_cell  = depa_pitcell_temp;

        djset.mergeAintoB(depa_set, newlabel); //A has a parent now
        djset.mergeAintoB(depb_set, newlabel); //B has a parent now

        place_in_path.push_back(NONE);
        heap_top.push_back(merge_heaps(heap_top[depa_set], heap_top[depb_set]));

        //If the path is not empty its end leads to one of those just now taken off it, and
        //goes on from there
      }
    }
  }
  progress.stop();

  RDLOG_TIME_USE<<"t Time to construct Depression Hierarchy = "<<timer_dephier.stop()<<" s";


  //At this point we have a 2D array in which each cell is labeled. This label
  //corresponds to either the root node (the ocean) or a leaf node of a binary
  //tree representing the hierarchy of depressions.

  //The labels array has been modified in place. The depression hierarchy is
  //returned.

}



//Centralized convenience over the shared ConstructHierarchy primitive: construct the
//hierarchy (paper D) then compute volumes (paper §6.4: CalculateMarginalVolumes then
//CalculateTotalVolumes) on the whole grid. Behaviour is identical to the pre-split fused
//implementation. This is the CENTRAL path only -- a distributed build instead calls
//ConstructHierarchy once on rank 0, then distributes the marginal-volume walk across
//tiles (each rank over its own cells, the per-depression partials reduced) and runs the
//grid-free CalculateTotalVolumes centrally; it never calls this wrapper.
template<class elev_t>
void ConstructHierarchyAndVolumes(
  DepressionHierarchy<elev_t> &depressions,
  std::vector<Outlet<elev_t>> &outlets,
  const Array2D<elev_t>       &dem,
  const Array2D<dh_label_t>   &label,
  std::vector<ChoiceByPosition<elev_t>> *by_position = nullptr
){
  ConstructHierarchy<elev_t>(depressions, outlets, by_position);

  Timer timer_volumes;
  timer_volumes.start();

  CalculateMarginalVolumes(depressions, dem, label);

  CalculateTotalVolumes(depressions);

  RDLOG_TIME_USE<<"t Time to calculate volumes = "<<timer_volumes.stop()<<" s";
}



//Serial convenience wrapper preserving the original public interface: run the flood +
//outlet discovery (FloodAndAssignDepressions, paper A-C) then the hierarchy assembly +
//volumes (ConstructHierarchyAndVolumes, paper D + §6.4). Behaviour is identical to the
//pre-split implementation.
template<class elev_t, Topology topo>
DepressionHierarchy<elev_t> GetDepressionHierarchy(
  const Array2D<elev_t> &dem,
  Array2D<dh_label_t>   &label,
  Array2D<int8_t>       &flowdirs,
  std::vector<ChoiceByPosition<elev_t>> *by_position = nullptr
){
  DepressionHierarchy<elev_t> depressions;
  std::vector<Outlet<elev_t>> outlets;
  FloodAndAssignDepressions<elev_t,topo>(dem, label, flowdirs, depressions, outlets);
  ConstructHierarchyAndVolumes<elev_t>(depressions, outlets, dem, label, by_position);
  return depressions;
}



template<class elev_t>
void CalculateMarginalVolumes(
  DepressionHierarchy<elev_t> &deps,
  const Array2D<elev_t>       &dem,
  const Array2D<dh_label_t>   &label
){
  ProgressBar progress;

  RDLOG_PROGRESS<<"p Calculating depression marginal volumes...";

  const HolderOfCell<elev_t> holder(deps);

  //Get the marginal depression cell counts and total elevations
  progress.start(dem.size());
  #pragma omp parallel default(none) shared(progress,deps,dem,label,holder)
  {
    std::vector<uint32_t> cell_counts     (deps.size(), 0);
    std::vector<double>   total_elevations(deps.size(), 0);

    #pragma omp for
    for(unsigned int i=0;i<dem.size();i++){
      ++progress;
      const auto clabel = holder(label(i), dem(i));

      if(clabel==OCEAN)
        continue;

      cell_counts[clabel]++;
      total_elevations[clabel] += dem(i);
    }

    #pragma omp critical
    for(unsigned int i=0;i<deps.size();i++){
      deps[i].cell_count      += cell_counts[i];
      deps[i].total_elevation += total_elevations[i];
    }
  }
  progress.stop();
}



template<class elev_t>
void CalculateTotalVolumes(
  DepressionHierarchy<elev_t> &deps
){
  ProgressBar progress;

  RDLOG_PROGRESS<<"p Calculating depression total volumes...";
  //Calculate total depression volumes and cell counts
  progress.start(deps.size());
  for(unsigned int d=0;d<deps.size();d++){
    ++progress;

    auto &dep = deps.at(d);
    if(dep.lchild!=NO_VALUE){
      assert(dep.rchild!=NO_VALUE); //Either no children or two children
      assert(dep.lchild<d);         //ID of child must be smaller than parent's
      assert(dep.rchild<d);         //ID of child must be smaller than parent's
      dep.cell_count      += deps.at(dep.lchild).cell_count;
      dep.total_elevation += deps.at(dep.lchild).total_elevation;
      dep.cell_count      += deps.at(dep.rchild).cell_count;
      dep.total_elevation += deps.at(dep.rchild).total_elevation;
    }
    //This has to be after the foregoing because the cells added by the if-
    //clauses have additional volume above their spill elevations that cannot be
    //counted simply by adding their volumes to their parent depression.
    dep.dep_vol = dep.cell_count*static_cast<double>(dep.out_elev)-dep.total_elevation;

    assert(dep.lchild==NO_VALUE || fp_le(deps.at(dep.lchild).dep_vol+deps.at(dep.rchild).dep_vol,dep.dep_vol));
  }
  progress.stop();
}



//The cells of each leaf depression of a raster in the order in which water covers them
//(filling_order.hpp). `label` is as GetDepressionHierarchy left it.
template<class elev_t>
FillingOrder CellsInFillingOrder(
  const Array2D<elev_t>             &dem,
  const Array2D<dh_label_t>         &label,
  const DepressionHierarchy<elev_t> &deps
){
  return CellsInFillingOrder(dem.size(), deps.size(),
    [&](const std::size_t c){ return label(static_cast<typename Array2D<dh_label_t>::i_t>(c)); },
    [&](const std::size_t c){ return dem(static_cast<typename Array2D<elev_t>::i_t>(c)); });
}



//Utility function for doing various relabelings based on the depression
//hierarchy.
template<class elev_t>
void LastLayer(Array2D<dh_label_t> &label, const Array2D<elev_t> &dem, const DepressionHierarchy<elev_t> &depressions){
  #pragma omp parallel for collapse(2)
  for(int y=0;y<label.height();y++)
  for(int x=0;x<label.width();x++){
    auto mylabel = label(x,y);
    while(true){
      if(dem(x,y)>=depressions.at(mylabel).out_elev)
        mylabel = depressions.at(mylabel).parent;
      else {
        if(mylabel!=0)
          mylabel = -3;
        break;
      }
    }
    label(x,y) = mylabel;
  }
}

}
