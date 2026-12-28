// dh_read -- reads the elevations that a depression hierarchy is built from.
//
// Where the ground ties, the northernmost cell comes first, and of those the westernmost (dephier/sill.hpp). The library
// goes by cell number, which says the same only if row 0 is the northern edge and column 0 the western one. So a raster
// that is stored any other way is refused here: the answer would be another convention, and nothing would show it.
#pragma once

#include <richdem/common/Array2D.hpp>

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

// `g`: GDAL's six numbers. Rows run from north to south, and columns from west to east, along the axes of the map.
inline bool is_north_up(const std::vector<double> &g){
  return g.size()==6 && g[1]>0 && g[2]==0 && g[4]==0 && g[5]<0;
}

// A raster with no georeference passes: richdem gives it a north-up one, with a warning. Its first row is then "north".
//
// Where the raster's NoData is NaN, its NoData cells get a number, the lowest there is, and that becomes the NoData value.
// NaN equals nothing, itself included, so richdem's isNoData() would find none of them, and the programs here would take
// them for land. A NaN in a raster with another NoData value stays, and the library refuses it.
inline richdem::Array2D<float> ReadNorthUp(const std::string &filename){
  richdem::Array2D<float> dem(filename);
  if(std::isnan(dem.noData())){
    const float no_data = std::numeric_limits<float>::lowest();
    for(unsigned i=0;i<dem.size();i++)
      if(std::isnan(dem(i))) dem(i) = no_data;
    dem.setNoData(no_data);
  }
  if(!is_north_up(dem.geotransform)){
    std::cerr<<"E '"<<filename<<"' is not north-up (rows from north to south, columns from west to east, no rotation). "
             <<"Where the ground ties, the hierarchy goes by position, and would do so wrongly. "
             <<"This writes a north-up copy with the same cells: gdalwarp -tr "<<std::setprecision(17)<<std::abs(dem.geotransform[1])<<" "<<std::abs(dem.geotransform[5])
             <<" '"<<filename<<"' <new file>  (not for a rotated raster, which must be resampled).\n";
    std::exit(EXIT_FAILURE);
  }
  return dem;
}
