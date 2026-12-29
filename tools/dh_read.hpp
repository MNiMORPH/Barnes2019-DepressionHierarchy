// dh_read -- reads the elevations that a depression hierarchy is built from.
//
// Where the ground ties, the northernmost cell comes first, and of those the westernmost (dephier/sill.hpp). The library
// goes by cell number, which says the same only if row 0 is the northern edge and column 0 the western one. So a raster
// that is stored any other way is refused here: the answer would be another convention, and nothing would show it.
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/io/raster.hpp>

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <array>
#include <string>

// `g`: GDAL's six numbers. Rows run from north to south, and columns from west to east, along the axes of the map.
inline bool is_north_up(const std::array<double,6> &g){
  return g[1]>0 && g[2]==0 && g[4]==0 && g[5]<0;
}

// A raster with no georeference passes, and gets the north-up one that richdem used to give such a raster before its
// version 3 (origin at 1000, 1000 and cells of 1 by 1), so that what is written from it is placed as it was. Its first
// row is then "north".
//
// Where the raster's NoData is NaN, its NoData cells get a number, the lowest there is, and that becomes the NoData value.
// richdem's is_no_data() finds such cells since its version 3, but NaN equals nothing, itself included, and the programs
// here also compare elevations with the NoData value. A NaN in a raster with another NoData value stays, and the library refuses it.
//
// `meta`, if given, receives the georeference, the projection and the tags, for a raster written from this one.
inline richdem::Array2D<float> ReadNorthUp(const std::string &filename, richdem::RasterMetadata *const meta = nullptr){
  auto raster = richdem::read_raster<float>(filename);
  auto &dem   = raster.grid;
  if(!raster.meta.geotransform)
    raster.meta.geotransform = std::array<double,6>{{1000., 1., 0., 1000., 0., -1.}};
  const auto &geotransform = *raster.meta.geotransform;
  if(dem.has_no_data() && std::isnan(dem.no_data())){
    const float no_data = std::numeric_limits<float>::lowest();
    for(unsigned i=0;i<dem.size();i++)
      if(std::isnan(dem(i))) dem(i) = no_data;
    dem.set_no_data(no_data);
  }
  if(!is_north_up(geotransform)){
    std::cerr<<"E '"<<filename<<"' is not north-up (rows from north to south, columns from west to east, no rotation). "
             <<"Where the ground ties, the hierarchy goes by position, and would do so wrongly. "
             <<"This writes a north-up copy with the same cells: gdalwarp -tr "<<std::setprecision(17)<<std::abs(geotransform[1])<<" "<<std::abs(geotransform[5])
             <<" '"<<filename<<"' <new file>  (not for a rotated raster, which must be resampled).\n";
    std::exit(EXIT_FAILURE);
  }
  if(meta) *meta = raster.meta;
  return std::move(dem);
}
