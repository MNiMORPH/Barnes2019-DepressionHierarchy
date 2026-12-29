// dh_by_position -- says how often, and shows where, position and not the ground decided a depression hierarchy.
//
// Where the ground ties, the northernmost place comes first, and of those the westernmost (dephier/sill.hpp). That is a
// convention, so whoever uses the hierarchy should be able to see where it was needed. Only choices between different
// depressions count. Many of them say that the elevations are too coarse to tell where the water goes there.
//
// Each choice is read where it is made: how cells drain in dh_drainage.hpp, and how depressions spill in
// ConstructHierarchy (ChoiceByPosition). Serial, on the whole map. The tiled builds make the same choices.
#pragma once

#include "dh_drainage.hpp"

#include <richdem/common/array2d.hpp>
#include <richdem/io/raster.hpp>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// The values of the map. A place with two of them has the higher.
enum ByPositionMap : std::uint8_t {
  BY_GROUND     = 0,
  SLOPING_CELL  = 1,                                            // a cell with equal lowest neighbors
  FLAT_CELL     = 2,                                            // a cell of a flat with equal places beside it
  LEAF_SILL     = 3,                                            // the rim cell that a leaf depression spills over
  MERGED_SILL   = 4,                                            // the same for a merged depression, or for a merger in a ring
  OCEAN_CELLS   = 255                                           // NoData
};

// Prints the counts. With a prefix, also writes <prefix>-by-position.tif (ByPositionMap) and
// <prefix>-by-position-sills.csv, a point for each choice between sills, in the DEM's coordinates.
// `deps` is numbered as in the hierarchy's other outputs. `meta` is the DEM's, as ReadNorthUp() gives it, and `command`
// goes into the history of the raster that is written.
inline void ReportByPosition(
  const richdem::Array2D<float>                  &dem,
  const richdem::RasterMetadata                  &meta,
  const std::vector<char>                        &ocean,        // per cell: whether the build began with it as ocean
  const dh::DepressionHierarchy<float>           &deps,
  const std::vector<dh::ChoiceByPosition<float>> &sills,
  const std::string                              &prefix  = "",
  const std::string                              &command = ""
){
  using Choice = dh::ChoiceByPosition<float>;
  const int W=dem.width(), H=dem.height();
  const auto tile  = DrainTiles({0,W}, W, H, [&](int x,int y){ return dem(x,y); }, [&](int x,int y){ return ocean[dem.xy_to_i(x,y)]!=0; });
  const auto cells = tile.at(0).decided_by_position();

  const auto is_leaf = [&](const dh::dh_label_t d){ return deps.at(d).lchild==dh::NO_VALUE; };
  std::size_t leaves=0, leaves_open=0, merged_open=0, rings=0, flat_cells=0;
  for(std::size_t d=1;d<deps.size();d++) leaves += is_leaf(d);
  for(const auto &s: sills){
    if(s.of==Choice::Of::MERGER) rings++;
    else if(is_leaf(s.dep))      leaves_open++;
    else                         merged_open++;
  }
  for(const auto c: cells.cell) flat_cells += c==TileDrainage::ByPosition::FLAT;

  std::cout<<"DECIDED BY POSITION (north, then west), because the ground ties:\n"
           <<"  ways out of leaf depressions   "<<leaves_open       <<" of "<<leaves<<"\n"
           <<"  ways out of merged depressions "<<merged_open       <<" of "<<(deps.empty() ? 0 : deps.size()-1-leaves)<<"\n"
           <<"  which of a ring merge first    "<<rings             <<"\n"
           <<"  flats                          "<<cells.flats_open  <<" of "<<cells.flats<<" ("<<flat_cells<<" cells)\n"
           <<"  sloping cells                  "<<cells.slopes_open <<" of "<<cells.slopes<<"\n";
  if(prefix.empty()) return;

  richdem::Array2D<std::uint8_t> map(W, H, BY_GROUND);
  map.set_no_data(OCEAN_CELLS);
  for(unsigned i=0;i<map.size();i++)
    map(i) = ocean[i] ? static_cast<std::uint8_t>(OCEAN_CELLS) : static_cast<std::uint8_t>(cells.cell[i]); // SLOPE and FLAT are 1 and 2
  for(const auto &s: sills){
    auto &here = map(s.taken.sill.out_cell);
    if(here==OCEAN_CELLS) continue;                             // an ocean cell as high as the rim: it is in the table
    const std::uint8_t is = s.of==Choice::Of::WAY_OUT && is_leaf(s.dep) ? LEAF_SILL : MERGED_SILL;
    here = std::max(here, is);
  }
  richdem::write_raster(prefix+"-by-position.tif", map, meta, command);

  const auto &g = meta.geotransform.value();
  const auto center = [&](const dh::flat_c_idx c, std::ostream &out){
    out<<std::setprecision(12)<<g[0]+(c%W+0.5)*g[1]<<","<<g[3]+(c/W+0.5)*g[5];
  };
  std::ofstream csv(prefix+"-by-position-sills.csv");
  csv<<"x,y,choice,depression,elevation,elevation_beyond,to_leaf,other_x,other_y,other_to_leaf\n";
  for(const auto &s: sills){
    center(s.taken.sill.out_cell, csv);
    csv<<","<<(s.of==Choice::Of::MERGER ? "ring" : is_leaf(s.dep) ? "leaf" : "merged")<<","<<s.dep
       <<std::setprecision(9)<<","<<s.taken.sill.out_elev<<","<<s.taken.sill.beyond_elev<<","<<s.taken.to<<",";
    center(s.other.sill.out_cell, csv);
    csv<<","<<s.other.to<<"\n";
  }
  if(!csv) throw std::runtime_error("could not write "+prefix+"-by-position-sills.csv");
}
