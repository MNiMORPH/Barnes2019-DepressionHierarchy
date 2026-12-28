// dephier_ties -- how often the ground leaves a choice of the depression hierarchy open, so that position decides it.
//
// The rules are in dephier/sill.hpp and dephier/flood_order.hpp: the lowest ground right there, and then position, which
// is a convention. This counts where the convention was used and it mattered: the choices between different depressions.
//   saddles: the ways out of each leaf depression. Merged depressions are not counted.
//   flats:   each connected level area with no lower neighbor, by the places that touch it.
//   slopes:  each other cell, by its lowest neighbors.
// Many of them say that the elevations are too coarse to tell where the water goes there.
#include "dh_read.hpp"
#include <dephier/dephier.hpp>
#include <richdem/common/Array2D.hpp>

#include <algorithm>
#include <iostream>
#include <set>
#include <string>
#include <vector>

namespace rd = richdem;
namespace dh = richdem::dephier;

int main(int argc, char **argv){
  if(argc!=3){
    std::cout<<"Syntax: "<<argv[0]<<" <Input DEM> <Ocean Level>\n";
    return -1;
  }
  const rd::Array2D<float> dem = ReadNorthUp(argv[1]);
  const float ocean_level = std::stof(argv[2]);
  const int W=dem.width(), H=dem.height();
  rd::Array2D<dh::dh_label_t> label(W,H,dh::NO_DEP);
  rd::Array2D<rd::flowdir_t>  fd(W,H,rd::NO_FLOW);
  for(unsigned i=0;i<dem.size();i++) if(dem.isNoData(i) || dem(i)==ocean_level) label(i)=dh::OCEAN;
  std::vector<char> ocean(dem.size());
  for(unsigned i=0;i<dem.size();i++) ocean[i] = label(i)==dh::OCEAN;
  dh::DepressionHierarchy<float> deps;
  std::vector<dh::Outlet<float>> outlets;
  dh::FloodAndAssignDepressions<float,rd::Topology::D8>(dem, label, fd, deps, outlets);

  // Saddles. Each depression's first outlet, and whether another agrees with it in the ground
  std::sort(outlets.begin(), outlets.end(), [](const auto &a, const auto &b){ return a.from!=b.from ? a.from<b.from : a.sill<b.sill; });
  long saddles=0, saddles_open=0;
  for(std::size_t i=0;i<outlets.size();i++){
    if(i>0 && outlets[i-1].from==outlets[i].from) continue;
    saddles++;
    if(i+1<outlets.size() && outlets[i+1].from==outlets[i].from){
      const auto &a=outlets[i].sill, &b=outlets[i+1].sill;
      saddles_open += a.out_elev==b.out_elev && a.beyond_elev==b.beyond_elev;
    }
  }

  // Flats and slopes
  const auto for_neighbors = [&](int c, auto f){
    const int x=c%W, y=c/W;
    for(int ny=std::max(0,y-1);ny<=std::min(H-1,y+1);ny++) for(int nx=std::max(0,x-1);nx<=std::min(W-1,x+1);nx++)
      if(nx!=x || ny!=y) f(ny*W+nx);
  };
  std::vector<float> lowest(dem.size());
  for(int c=0;c<W*H;c++){
    lowest[c]=dem(c);
    if(!ocean[c]) for_neighbors(c, [&](int b){ lowest[c]=std::min(lowest[c], dem(b)); });
  }
  const auto in_flat = [&](int c){ return !ocean[c] && lowest[c]==dem(c); };
  long flats=0, flats_open=0, flat_cells_open=0, slopes=0, slopes_open=0;
  std::vector<char> seen(dem.size(), 0);
  std::vector<int> cells;
  for(int c=0;c<W*H;c++){
    if(ocean[c] || seen[c]) continue;
    std::set<dh::dh_label_t> owners;                    // of the lowest ground there is to go to
    if(!in_flat(c)){
      slopes++;
      for_neighbors(c, [&](int b){ if(dem(b)==lowest[c]) owners.insert(label(b)); });
      slopes_open += owners.size()>1;
      continue;
    }
    flats++;
    float beside = dem(c);
    cells.assign(1,c);
    seen[c]=1;
    for(std::size_t i=0;i<cells.size();i++) for_neighbors(cells[i], [&](int b){
      if(dem(b)!=dem(c)) return;
      if(in_flat(b)){ if(!seen[b]){ seen[b]=1; cells.push_back(b); } return; }
      if(ocean[b] || lowest[b]>beside) return;
      if(lowest[b]<beside){ beside=lowest[b]; owners.clear(); }
      owners.insert(label(b));
    });
    if(owners.size()>1){ flats_open++; flat_cells_open+=cells.size(); }
  }
  std::cout<<"DECIDED BY POSITION: "
           <<saddles_open<<" of "<<saddles<<" lowest saddles of leaf depressions; "
           <<flats_open<<" of "<<flats<<" flats ("<<flat_cells_open<<" cells); "
           <<slopes_open<<" of "<<slopes<<" sloping cells\n";
  return 0;
}
