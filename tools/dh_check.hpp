// dh_check -- the per-cell checks of a tiled build, shared by the in-process stitch and the distributed harness.
#pragma once

#include "dh_drainage.hpp"
#include "dh_flats.hpp"

#include <dephier/dephier.hpp>
#include <richdem/common/array2d.hpp>

#include <iostream>
#include <string>

// The serial flood's hierarchy, with its labels and flow directions
struct SerialBuild {
  rd::Array2D<dh::dh_label_t>    label;
  rd::Array2D<int8_t>            fd;
  dh::DepressionHierarchy<float> deps;
};

// Each cell is in the same leaf depression as in serial. Leaves are named by their pits, so numbering does not matter.
inline bool CheckLabels(const std::string &verdict, const std::string &about, const SerialBuild &serial,
                        const dh::DepressionHierarchy<float> &deps, const rd::Array2D<dh::dh_label_t> &label){
  const auto pit = [](const dh::DepressionHierarchy<float> &d, dh::dh_label_t l){ return l==dh::OCEAN ? dh::NO_VALUE : d.at(l).pit_cell; };
  long differ=0;
  for(unsigned i=0;i<label.size();i++) differ += pit(deps,label(i))!=pit(serial.deps,serial.label(i));
  std::cout<<verdict<<(differ ? "-DIFFER " : "-MATCH ")<<about<<" label_diff="<<differ<<"/"<<label.size()<<"\n";
  return differ==0;
}

// Flow directions: (1) `fd` is that of the same map in one tile, cell for cell, so it does not depend on the cuts;
// (2) where a cell has a lower neighbor, it is that of the serial flood, or it leads to another cell of the same elevation
// and the same leaf depression. Serial decides between such cells by the order in which its sweep went over a flat, which
// the ground does not determine. They are counted as `tied`. On flats the directions are those of RichDEM's resolve_flats
// (dh_flats.hpp), for which land at the edge of the map drains off it.
template<class IsOcean>
bool CheckFlowdirs(const std::string &verdict, const std::string &about, const rd::Array2D<float> &dem, const SerialBuild &serial,
                   IsOcean is_ocean, const rd::Array2D<int8_t> &fd){
  const int W=dem.width(), H=dem.height();
  const auto whole = DrainTiles({0,W}, W, H, [&](int x,int y){ return dem(x,y); }, is_ocean);
  rd::Array2D<int8_t> uncut(W,H,rd::NO_FLOW);
  for(int y=0;y<H;y++) for(int x=0;x<W;x++) uncut(x,y) = whole[0].direction_of(x,y);
  ResolveFlatFlowdirs(dem, uncut);
  long cut_diff=0, serial_diff=0, tied=0, land=0;
  for(int y=0;y<H;y++) for(int x=0;x<W;x++){
    if(dem.is_no_data(x,y)) continue;
    land++;
    cut_diff += fd(x,y)!=uncut(x,y);
    if(is_ocean(x,y) || whole[0].is_flat(x,y) || fd(x,y)==serial.fd(x,y)) continue;
    const int a=fd(x,y), b=serial.fd(x,y);
    const int ax=x+rd::d8x[a], ay=y+rd::d8y[a], bx=x+rd::d8x[b], by=y+rd::d8y[b];
    const bool same = a!=rd::NO_FLOW && dem(ax,ay)==dem(bx,by) && serial.label(ax,ay)==serial.label(bx,by);
    (same ? tied : serial_diff)++;
  }
  const bool ok = cut_diff==0 && serial_diff==0;
  std::cout<<verdict<<(ok ? "-MATCH " : "-DIFFER ")<<about<<" cut_diff="<<cut_diff<<" serial_diff="<<serial_diff<<" tied="<<tied<<" of "<<land<<"\n";
  return ok;
}
