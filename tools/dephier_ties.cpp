// dephier_ties -- how often, and where, the ground leaves a choice of the depression hierarchy open, so that position
// decides it. What dephier.exe reports of this, without the hierarchy itself (tools/dh_by_position.hpp).
#include "dh_by_position.hpp"
#include "dh_read.hpp"

#include <dephier/dephier.hpp>
#include <richdem/common/array2d.hpp>

#include <iostream>
#include <string>
#include <vector>

namespace rd = richdem;

int main(int argc, char **argv){
  if(argc!=3 && argc!=4){
    std::cout<<"Syntax: "<<argv[0]<<" <Input DEM> <Ocean Level> [Output Prefix]\n"
             <<"With a prefix, writes <prefix>-by-position.tif and <prefix>-by-position-sills.csv.\n";
    return -1;
  }
  rd::RasterMetadata meta;
  const rd::Array2D<float> dem = ReadNorthUp(argv[1], &meta);
  const float ocean_level = std::stof(argv[2]);
  rd::Array2D<dh::dh_label_t> label(dem.width(), dem.height(), dh::NO_DEP);
  rd::Array2D<rd::flowdir_t>  fd   (dem.width(), dem.height(), rd::NO_FLOW);
  std::vector<char> ocean(dem.size());
  for(unsigned i=0;i<dem.size();i++){
    ocean[i] = dem.is_no_data(i) || dem(i)==ocean_level;
    if(ocean[i]) label(i) = dh::OCEAN;
  }
  dh::DepressionHierarchy<float> deps;
  std::vector<dh::Outlet<float>> outlets;
  std::vector<dh::ChoiceByPosition<float>> sills;
  dh::FloodAndAssignDepressions<float,rd::Topology::D8>(dem, label, fd, deps, outlets);
  dh::ConstructHierarchy(deps, outlets, &sills);
  ReportByPosition(dem, meta, ocean, deps, sills, argc==4 ? argv[3] : "", std::string("dephier_ties.exe ")+argv[1]+" "+argv[2]);
  return 0;
}
