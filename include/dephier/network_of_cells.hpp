//THE NETWORK OF RECTANGULAR CELLS IN A LIST. Each cell has a column x and a row y, and
//the box around them need not be full: ocean, land outside the study area, and holes are
//places with no cell, and take no memory. A cell's neighbors are those around it that are
//in the list, in the order the raster code visits them. A full raster is the list that
//holds every cell.
//
//What lies at a place with no cell (the sea, land beyond the study area, a wall) is said
//by the caller, as an exit of some kind at some level, or none (network_hierarchy.hpp).
//
//First written for the Water Table Model (WTM, src/network_of_cells.hpp).
#pragma once

#include "network_hierarchy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace richdem::dephier {

struct ListedCells {
  std::vector<int>          x, y;      //In the raster's order: row by row from the north, and along each row from the west
  std::vector<float>        elevation; //m
  std::vector<double>       area;      //m2
  std::vector<std::uint8_t> ocean;     //1: an ocean cell. All 0 where the ocean is not in the list.
  exit_kind_t ocean_kind = NO_EXIT;    //As in SurfaceNetwork
};

struct Exit {
  exit_kind_t kind  = NO_EXIT;
  float       level = 0; //m
};

//WHETHER CELLS ARE NUMBERED BY POSITION: from north to south (rows y, counted from the north),
//and along each row from west to east (columns x). Ties go by cell number, which means the
//northernmost and then the westernmost only for cells numbered so (sill.hpp). NetworkOfCells
//refuses another order. NetworkOfPlaces takes any, and a hierarchy of it is still a right
//one: a caller that means its ties to go by position asserts this of its own cells.
//`place(c)` is cell c's column and row.
template<class PlaceOf>
bool NumberedNorthThenWest(const std::size_t cells, const PlaceOf &place){
  for(std::size_t c=1;c<cells;c++){
    const auto [x0,y0] = place(c-1);
    const auto [x1,y1] = place(c);
    if(!(y0<y1 || (y0==y1 && x0<x1)))
      return false;
  }
  return true;
}

//THE NEIGHBORS AND EXITS OF RECTANGULAR CELLS, however they are numbered: cell c is at
//place(c) (its column and row), and at(x,y) is the number of the cell at a place, or -1
//where the network has none. A cell whose own place at() does not know is not part of the
//network: it has no neighbors and no exit, and `ocean` must be 1 there. Only numbers that go
//from north to south, and then from west to east, make ties go by position (network_hierarchy.hpp).
//
//`outside(c,x,y)` is the exit from cell c towards the place (x,y), where there is no cell.
//A cell beside several such places has one exit, the lowest, and of equals the one with
//the smaller kind.
template<Topology topo = Topology::D8, class PlaceOf, class CellAt, class Outside>
SurfaceNetwork NetworkOfPlaces(
  std::vector<float>        elevation,
  std::vector<double>       area,
  std::vector<std::uint8_t> ocean,
  const exit_kind_t         ocean_kind,
  const PlaceOf            &place,
  const CellAt             &at,
  const Outside            &outside
){
  constexpr auto dx         = get_dx_for_topology<topo>();
  constexpr auto dy         = get_dy_for_topology<topo>();
  constexpr auto neighbours = get_nmax_for_topology<topo>();
  const std::size_t n       = elevation.size();
  if(area.size()!=n || ocean.size()!=n)
    throw std::runtime_error("network of cells: the lists differ in length");

  SurfaceNetwork net;
  net.exit_kind.assign(n, NO_EXIT);
  net.exit_level.assign(n, 0);
  net.first.reserve(n+1);
  net.first.push_back(0);
  for(std::size_t c=0;c<n;c++){
    const auto [x,y]  = place(c);
    const bool member = at(x,y)==static_cast<std::int64_t>(c);
    if(!member && !ocean[c])
      throw std::runtime_error("network of cells: a land cell has no place in the network");
    for(int k=1; member && k<=neighbours; k++){
      const int nx         = x+dx[k];
      const int ny         = y+dy[k];
      const std::int64_t b = at(nx,ny);
      if(b>=0){
        net.neighbor.push_back(static_cast<NetworkCell>(b));
        continue;
      }
      const Exit there = outside(c,nx,ny);
      if(there.kind==NO_EXIT)
        continue;
      if(net.exit_kind[c]==NO_EXIT || there.level<net.exit_level[c]
         || (there.level==net.exit_level[c] && there.kind<net.exit_kind[c])){
        net.exit_kind[c]  = there.kind;
        net.exit_level[c] = there.level;
      }
    }
    net.first.push_back(net.neighbor.size());
  }
  net.elevation  = std::move(elevation);
  net.area       = std::move(area);
  net.ocean      = std::move(ocean);
  net.ocean_kind = ocean_kind;
  return net;
}

//The same of a list in the raster's order. `outside(x,y,ground)`: the exit from a listed
//cell, whose ground is given, towards a place that is not in the list.
template<Topology topo = Topology::D8, class Outside>
SurfaceNetwork NetworkOfCells(ListedCells cells, const Outside &outside){
  const auto &x       = cells.x;
  const auto &y       = cells.y;
  const std::size_t n = x.size();
  if(y.size()!=n || cells.elevation.size()!=n || cells.area.size()!=n || cells.ocean.size()!=n)
    throw std::runtime_error("network of cells: the lists differ in length");
  if(!NumberedNorthThenWest(n, [&](const std::size_t c){ return std::pair{x[c], y[c]}; }))
    throw std::runtime_error("network of cells: the cells are not in the raster's order, or one is listed twice");

  //Where each row starts in the list, so that a cell is looked for in its own row
  const int top  = n ? y.front() : 0;
  const int rows = n ? y.back()-top+1 : 0;
  std::vector<std::size_t> row_first(static_cast<std::size_t>(rows)+1, 0);
  for(std::size_t c=0;c<n;c++)
    row_first[static_cast<std::size_t>(y[c]-top)+1]++;
  for(std::size_t r=1;r<row_first.size();r++)
    row_first[r] += row_first[r-1];
  const auto cell_at = [&](const int column, const int row) -> std::int64_t {
    if(row<top || row>=top+rows)
      return -1;
    const auto r    = static_cast<std::size_t>(row-top);
    const auto from = x.begin()+static_cast<std::ptrdiff_t>(row_first[r]);
    const auto to   = x.begin()+static_cast<std::ptrdiff_t>(row_first[r+1]);
    const auto at   = std::lower_bound(from, to, column);
    return at!=to && *at==column ? at-x.begin() : -1;
  };

  const std::vector<float> ground = cells.elevation;
  return NetworkOfPlaces<topo>(
    std::move(cells.elevation), std::move(cells.area), std::move(cells.ocean), cells.ocean_kind,
    [&](const std::size_t c){ return std::pair{x[c], y[c]}; },
    cell_at,
    [&](const std::size_t c, const int column, const int row){ return outside(column, row, ground[c]); }
  );
}

//Every cell of a raster, row-major, its ocean cells with it, and nothing beyond the map's
//edge: water does not leave there. As a network it has the hierarchy that
//GetDepressionHierarchy gives the raster. `row_area` is a cell's area by row.
template<Topology topo = Topology::D8, class IsOcean>
SurfaceNetwork NetworkOfRaster(
  const int                  nx,
  const int                  ny,
  const float               *elevation,
  const std::vector<double> &row_area,
  const IsOcean             &is_ocean,
  const exit_kind_t          ocean_kind
){
  ListedCells cells;
  cells.ocean_kind = ocean_kind;
  std::size_t c = 0;
  for(int j=0;j<ny;j++)
  for(int i=0;i<nx;i++,c++){
    cells.x.push_back(i);
    cells.y.push_back(j);
    cells.elevation.push_back(elevation[c]);
    cells.area.push_back(row_area.at(static_cast<std::size_t>(j)));
    cells.ocean.push_back(is_ocean(c) ? 1 : 0);
  }
  return NetworkOfCells<topo>(std::move(cells), [](int, int, float){ return Exit{}; });
}

}
