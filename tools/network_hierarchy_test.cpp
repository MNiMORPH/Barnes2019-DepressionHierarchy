// network_hierarchy_test -- unit cases for the depression hierarchy of a network of cells
// (dephier/network_hierarchy.hpp), its builders (dephier/network_of_cells.hpp), and the order of the sills
// (dephier/sill.hpp).
//
//   A. A raster, as a network, has the raster's hierarchy: every field, label, and receiver, by exact equality.
//   B. Exits in place of ocean cells drain the land as before.
//   C. An outline with a hole and a one-cell neck, worked by hand (areas unequal), the hole a wall and then an exit.
//   D. Kinds of exit told apart, in what drains and in what spills.
//   E. Ties between sills: the spill goes to the lower ground beyond, whichever side the rim cell belongs to.
//   F. The same terrain in boxes of different margins has the same hierarchy, cell for cell.
//   G. What is refused, and records with fields of the caller's own.
//   H. Flats: no depression without depth, and which of the depressions that reach a flat gets it (dephier/flood_order.hpp).
//
// B, C, D, and G are ported from WTM's src/test_network_hierarchy.cpp. Built without GDAL: the network path needs none.
// Argument: the folder of test_cases, for the DEMs that A reads.

#define DOCTEST_CONFIG_IMPLEMENT
#include <doctest.h>

#include "dh_canonical.hpp"

#include <dephier/dephier.hpp>
#include <dephier/network_hierarchy.hpp>
#include <dephier/network_of_cells.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <set>
#include <random>
#include <string>
#include <tuple>
#include <vector>

namespace rd = richdem;
namespace dh = richdem::dephier;
using dh::DRAINS_OUT;
using dh::Exit;
using dh::NO_RECEIVER;
using dh::NO_VALUE;
using dh::OCEAN;

static std::string test_cases_dir;

// Kinds of exit, as a caller would name them. WTM's: coast, catchment boundary.
constexpr dh::exit_kind_t none = dh::NO_EXIT, S = 1, B = 2;

using Cells  = std::vector<dh::NetworkCell>;
using Labels = std::vector<dh::dh_label_t>;
using Kinds  = std::vector<dh::exit_kind_t>;

// ---- rasters to try: made-up ground on small maps ('#' is land), and the DEMs of test_cases ----
struct Raster {
  std::string        name;
  int                nx=0, ny=0;
  std::vector<float> z;
  std::vector<char>  sea;
};

static double made_up_ground(int i, int c, int j){ return 100.0*std::sin(1.0+12.9898*c) + 0.37*j - 0.11*i; }

static std::vector<Raster> made_up(double step, float sea){
  const std::vector<std::pair<std::string,std::vector<std::string>>> maps = {
    {"island one cell wide",        {"......","..#...","..#...","..###.","....#.","......"}},
    {"a single land cell",          {".....",".....","..#..","....."}},
    {"land cell in the corner",     {"....","....","...#"}},
    {"a one-cell inlet",            {"........",".######.","....###.",".######.",".######.","........"}},
    {"a one-cell strait",           {"........",".###.##.",".###.##.",".###.##.",".###.##.","........"}},
    {"land at edges and corners",   {"##....#","#......","...#...","......#","#..#..#"}},
    {"an enclosed patch of ocean",  {"########","#......#","#.####.#","#.#..#.#","#.####.#","#......#","########"}},
    {"an island",                   {"........","...##...","..#####.",".######.",".#####..","..###...","...#....","........"}}};
  std::vector<Raster> all;
  const auto add = [&](const std::string &name, int nx, int ny, auto land){
    Raster r; r.name=name; r.nx=nx; r.ny=ny;
    for(int j=0;j<ny;j++) for(int i=0;i<nx;i++){
      const double g = made_up_ground(i, j*nx+i, j);
      r.sea.push_back(!land(i,j));
      r.z.push_back(land(i,j) ? (float)(step>0 ? step*std::floor(g/step) : g) : sea);
    }
    all.push_back(r);
  };
  for(const auto &m : maps)
    add(m.first, m.second[0].size(), m.second.size(), [&](int i,int j){ return m.second[j][i]=='#'; });
  add("a large island", 60, 45, [](int i,int j){ return i>0 && j>0 && i<59 && j<44 && !(i>20 && i<24 && j>10 && j<30); });
  return all;
}

// An ESRI ASCII grid. As in the other tools: NoData and 0 m are ocean.
static Raster read_asc(const std::string &name){
  std::ifstream in(test_cases_dir+"/"+name);
  Raster r; r.name=name;
  std::string key; double v, nodata=-9999;
  for(int i=0;i<6 && in>>key>>v;i++){
    if(key=="ncols") r.nx=(int)v;
    if(key=="nrows") r.ny=(int)v;
    if(key=="NODATA_value") nodata=v;
  }
  while(in>>v){ r.z.push_back((float)v); r.sea.push_back(v==nodata || v==0); }
  return r;
}

template<rd::Topology topo>
static void raster_as_network(const Raster &r, std::size_t &merged, std::size_t &through){
  CAPTURE(r.name);
  rd::Array2D<float>          dem  (r.nx, r.ny);
  rd::Array2D<dh::dh_label_t> label(r.nx, r.ny, dh::NO_DEP);
  rd::Array2D<rd::flowdir_t>  fd   (r.nx, r.ny, rd::NO_FLOW);
  for(unsigned i=0;i<dem.size();i++){ dem(i)=r.z[i]; if(r.sea[i]) label(i)=OCEAN; }
  const auto a = dh::GetDepressionHierarchy<float,topo>(dem, label, fd);
  const auto h = dh::GetNetworkDepressionHierarchy(dh::NetworkOfRaster<topo>(
    r.nx, r.ny, r.z.data(), std::vector<double>(r.ny,1.0), [&](std::size_t c){ return r.sea[c]!=0; }, S));

  REQUIRE(h.deps.size()==a.size());
  for(std::size_t d=0;d<a.size();d++){
    CAPTURE(d);
    const auto &x=a[d]; const auto &y=h.deps[d];
    CHECK(x.pit_cell==y.pit_cell);     CHECK(x.out_cell==y.out_cell); CHECK(x.parent==y.parent);
    CHECK(x.odep==y.odep);             CHECK(x.geolink==y.geolink);   CHECK(x.pit_elev==y.pit_elev);
    CHECK(x.out_elev==y.out_elev);     CHECK(x.lchild==y.lchild);     CHECK(x.rchild==y.rchild);
    CHECK(x.ocean_parent==y.ocean_parent); CHECK(x.ocean_linked==y.ocean_linked);
    CHECK(x.dep_label==y.dep_label);   CHECK(x.cell_count==y.cell_count);
    if(d>0) CHECK(y.dep_area==(double)x.cell_count);
    if(d>0) CHECK(y.dep_vol==x.dep_vol);
    merged  += x.lchild!=NO_VALUE;
    through += x.ocean_parent && x.parent!=OCEAN;
  }
  constexpr auto dx=rd::get_dx_for_topology<topo>(); constexpr auto dy=rd::get_dy_for_topology<topo>();
  std::size_t differ=0;
  for(int j=0;j<r.ny;j++) for(int i=0;i<r.nx;i++){
    const std::size_t c=(std::size_t)j*r.nx+i;
    const auto f=fd(i,j);
    const dh::NetworkCell to = f==rd::NO_FLOW ? NO_RECEIVER : (dh::NetworkCell)((j+dy[f])*r.nx+i+dx[f]);
    differ += label(i,j)!=h.label[c] || h.receiver[c]!=to;
  }
  CHECK(differ==0);
}

TEST_CASE("A. A raster, as a network, has the raster's hierarchy"){
  std::size_t merged=0, through=0;
  for(const double step : {0.0, 25.0, 80.0}) for(const float sea : {0.0f, -500.0f, 25.0f}){
    CAPTURE(step); CAPTURE(sea);
    for(const auto &r : made_up(step, sea)){
      raster_as_network<rd::Topology::D8>(r, merged, through);
      raster_as_network<rd::Topology::D4>(r, merged, through);
    }
  }
  std::vector<std::string> names;
  for(int i=1;i<=12;i++){ names.push_back("testdem"+std::to_string(i)+".dem"); names.push_back("kerry_test"+std::to_string(i)+".dem"); }
  for(const auto &name : names){
    const auto r = read_asc(name);
    REQUIRE(r.z.size()==(std::size_t)r.nx*r.ny);
    REQUIRE(!r.z.empty());
    raster_as_network<rd::Topology::D8>(r, merged, through);
  }
  // There must be depressions that merge, and some that drain through another, or this sees neither
  CHECK(merged>0);
  CHECK(through>0);
}

TEST_CASE("B. With exits in place of the ocean cells the land drains as before"){
  // On ground with no two cells alike
  for(const auto &r : made_up(0.0, 0.0f)){
    CAPTURE(r.name);
    const auto full = dh::GetNetworkDepressionHierarchy(dh::NetworkOfRaster(
      r.nx, r.ny, r.z.data(), std::vector<double>(r.ny,1.0), [&](std::size_t c){ return r.sea[c]!=0; }, S));
    dh::ListedCells cells;
    Cells on_map, id(r.z.size(), DRAINS_OUT);
    for(int j=0;j<r.ny;j++) for(int i=0;i<r.nx;i++){
      const std::size_t c=(std::size_t)j*r.nx+i;
      if(r.sea[c]) continue;
      id[c]=on_map.size(); on_map.push_back(c);
      cells.x.push_back(i); cells.y.push_back(j); cells.elevation.push_back(r.z[c]);
      cells.area.push_back(1); cells.ocean.push_back(0);
    }
    const auto land = dh::GetNetworkDepressionHierarchy(dh::NetworkOfCells(cells, [&](int x,int y,float){
      return x>=0 && x<r.nx && y>=0 && y<r.ny ? Exit{S,0.0f} : Exit{}; }));
    REQUIRE(land.deps.size()==full.deps.size());
    for(std::size_t d=1;d<land.deps.size();d++){
      CHECK(land.deps[d].parent==full.deps[d].parent);
      CHECK(land.deps[d].geolink==full.deps[d].geolink);
      CHECK(land.deps[d].out_elev==full.deps[d].out_elev);
      CHECK(land.deps[d].dep_vol==full.deps[d].dep_vol);
      CHECK(land.spill_leaves_by[d]==full.spill_leaves_by[d]);
    }
    for(std::size_t c=0;c<on_map.size();c++){
      CHECK(land.label[c]==full.label[on_map[c]]);
      const auto to=full.receiver[on_map[c]];
      CHECK(land.receiver[c]==(to==NO_RECEIVER ? NO_RECEIVER : id[to]));
    }
  }
}

// The outline. Its cells, with their ground (m):
//        x  1     2     3     4     5     6     7
//   y 1     5     4     5.5         8     9.5
//   y 2     3    hole   1     7     2     9    sea
//   y 3     5.25  6     5.75        8.25  9.75
// Cell (4,2) is the neck. The sea, at 0 m, is at (7,2) alone, which the three cells of column 6 touch. Every other place
// with no cell is a wall or, where the case says so, a boundary at the cell's own ground; the hole is what the case says.
// Numbered in the raster's order:
//          0  1  2     3  4
//          5     6  7  8  9
//         10 11 12    13 14
// An area of 1 m2 each, but for 2 at the cell of 1 m and 3 at the cell of 2 m.
static dh::SurfaceNetwork outline(const Exit hole, const bool boundary=false){
  dh::ListedCells cells;
  cells.x         = {1, 2, 3, 5, 6, 1, 3, 4, 5, 6, 1, 2, 3, 5, 6};
  cells.y         = {1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3};
  cells.elevation = {5.0f, 4.0f, 5.5f, 8.0f, 9.5f, 3.0f, 1.0f, 7.0f, 2.0f, 9.0f, 5.25f, 6.0f, 5.75f, 8.25f, 9.75f};
  cells.area.assign(15, 1.0);
  cells.area[6] = 2.0;
  cells.area[8] = 3.0;
  cells.ocean.assign(15, 0);
  return dh::NetworkOfCells(cells, [&](int x,int y,float ground){
    if(x==7 && y==2) return Exit{S,0.0f};
    if(x==2 && y==2) return hole;
    return boundary ? Exit{B,ground} : Exit{};
  });
}

TEST_CASE("C. An outline with a hole and a one-cell neck, the hole a wall"){
  const auto net = outline(Exit{});
  CHECK(Cells(net.neighbors_of(7).begin(), net.neighbors_of(7).end())==Cells{6, 2, 3, 8, 13, 12});
  CHECK(Cells(net.neighbors_of(5).begin(), net.neighbors_of(5).end())==Cells{0, 1, 11, 10});

  // The pits are at 1, 2, and 3 m: depressions 1, 2, and 3. 1 and 3 meet at 4 m and make 4; 4 meets 2 at the neck, 7 m,
  // and makes 5; 5 spills to the sea over (6,2), 9 m.
  const auto h = dh::GetNetworkDepressionHierarchy(net);
  REQUIRE(h.deps.size()==6);
  CHECK(h.label==Labels{3, 1, 1, 2, 0, 3, 1, 1, 2, 0, 3, 1, 1, 2, 0});
  CHECK(h.final_label==Labels{4, 1, 4, 5, 0, 3, 1, 4, 2, 0, 4, 4, 4, 5, 0});
  CHECK(h.receiver==Cells{5, 6, 6, 8, DRAINS_OUT, NO_RECEIVER, NO_RECEIVER, 6, NO_RECEIVER, DRAINS_OUT, 5, 6, 6, 8, DRAINS_OUT});
  CHECK(h.deps[0].ocean_linked==Labels{5});
  CHECK(h.spill_leaves_by==Kinds{none, none, none, none, none, S});

  // The volumes hold each cell's own area: with 1 m2 everywhere the first would be 3+0 = 3 m3, not 6.
  struct Hand { unsigned pit, out; float sill; unsigned parent, odep, geolink, l, r, count; double area, vol; };
  const unsigned no = NO_VALUE;
  const Hand hand[] = {{6, 1, 4.0f, 4, 3, 3, no, no, 2, 3.0, 6.0},
                       {8, 7, 7.0f, 5, 4, 1, no, no, 1, 3.0, 15.0},
                       {5, 1, 4.0f, 4, 1, 1, no, no, 1, 1.0, 1.0},
                       {6, 7, 7.0f, 5, 2, 2, 1, 3, 9, 10.0, 26.5},
                       {6, 9, 9.0f, 0, no, 0, 4, 2, 12, 15.0, 69.25}};
  for(std::size_t d=1;d<h.deps.size();d++){
    CAPTURE(d);
    const auto &dep=h.deps[d]; const Hand &by=hand[d-1];
    CHECK(dep.pit_cell==by.pit);     CHECK(dep.out_cell==by.out); CHECK(dep.out_elev==by.sill);
    CHECK(dep.parent==by.parent);    CHECK(dep.odep==by.odep);    CHECK(dep.geolink==by.geolink);
    CHECK(dep.lchild==by.l);         CHECK(dep.rchild==by.r);     CHECK(dep.ocean_parent==(d==5));
    CHECK(dep.cell_count==by.count); CHECK(dep.dep_area==doctest::Approx(by.area));
    CHECK(dep.dep_vol==doctest::Approx(by.vol));
  }
  // Each leaf's cells from the lowest up. The merged depressions, 4 and 5, have none of their own.
  const auto order = dh::CellsInFillingOrder(net, h);
  CHECK(order.cell==Cells{6, 1, 2, 12, 11, 7,  8, 3, 13,  5, 0, 10});
  CHECK(order.first==std::vector<std::size_t>{0, 0, 6, 9, 12, 12, 12});
  CHECK(order.new_level==std::vector<std::uint8_t>(12, 1));      // no two cells of a leaf are equally high
}

TEST_CASE("C. The same outline, the hole an exit at 3.5 m"){
  // 1 and 3 spill into the hole at its level, above their ground, before they can meet; 2 still spills over the neck into
  // 1 and leaves through it, so nothing merges.
  const auto h = dh::GetNetworkDepressionHierarchy(outline(Exit{B,3.5f}));
  REQUIRE(h.deps.size()==4);
  CHECK(h.label==Labels{3, 1, 1, 2, 0, 3, 1, 1, 2, 0, 3, 1, 1, 2, 0});
  CHECK(h.final_label==Labels{0, 0, 0, 0, 0, 3, 1, 0, 2, 0, 0, 0, 0, 0, 0});
  for(const int d : {1,2,3}){
    CHECK(h.deps[d].ocean_parent);
    CHECK(h.deps[d].lchild==NO_VALUE);
  }
  CHECK(h.deps[1].out_elev==3.5f); CHECK(h.deps[1].out_cell==6); CHECK(h.deps[1].parent==OCEAN);
  CHECK(h.deps[3].out_elev==3.5f); CHECK(h.deps[3].out_cell==5); CHECK(h.deps[3].parent==OCEAN);
  CHECK(h.deps[2].out_elev==7.0f); CHECK(h.deps[2].out_cell==7); CHECK(h.deps[2].parent==1);
  CHECK(h.deps[2].geolink==1);
  CHECK(h.deps[1].dep_vol==doctest::Approx(5.0));
  CHECK(h.deps[2].dep_vol==doctest::Approx(15.0));
  CHECK(h.deps[3].dep_vol==doctest::Approx(0.5));
  CHECK(h.deps[1].ocean_linked==Labels{2});
  CHECK(h.spill_leaves_by==Kinds{none, B, none, B});
}

TEST_CASE("D. An outline that is a boundary, with one place of coast"){
  // Every cell of the outline touches a place with no cell. The three pits drain out where they stand; the rest run inward
  // to them; and the three cells beside the sea, which is lower than their ground, to it.
  const auto net = outline(Exit{}, true);
  CHECK(net.exit_kind==Kinds{B, B, B, B, S, B, B, B, B, S, B, B, B, B, S});
  const auto h = dh::GetNetworkDepressionHierarchy(net);
  CHECK(h.deps.size()==1);
  CHECK(h.receiver==Cells{5, 6, 6, 8, DRAINS_OUT, DRAINS_OUT, DRAINS_OUT, 6, DRAINS_OUT, DRAINS_OUT, 5, 6, 6, 8, DRAINS_OUT});
  CHECK(h.cell_leaves_by==Kinds{B, B, B, B, S, B, B, B, B, S, B, B, B, B, S});
}

// A row of cells of 1 m2, with an exit off each end
static dh::SurfaceNetwork row_of(const std::vector<float> &z, const Exit left, const Exit right){
  dh::ListedCells cells;
  for(std::size_t i=0;i<z.size();i++){ cells.x.push_back(i); cells.y.push_back(0); }
  cells.elevation=z; cells.area.assign(z.size(),1.0); cells.ocean.assign(z.size(),0);
  const int n=z.size();
  return dh::NetworkOfCells(cells, [=](int x,int y,float){ return y!=0 ? Exit{} : x<0 ? left : x==n ? right : Exit{}; });
}

TEST_CASE("D. Two lakes side by side, one spilling over the boundary and one to the coast"){
  // The lake on the 1 spills at the first cell, by that cell's own exit. The lake on the 2 spills at the 4, its own cell,
  // onto the 3.5, which drains to the sea.
  const auto h = dh::GetNetworkDepressionHierarchy(row_of({3,1,5,2,4,3.5}, Exit{B,3.0f}, Exit{S,0.0f}));
  REQUIRE(h.deps.size()==3);
  CHECK(h.label==Labels{1, 1, 1, 2, 2, 0});
  CHECK(h.receiver==Cells{1, NO_RECEIVER, 1, NO_RECEIVER, 3, DRAINS_OUT});
  CHECK(h.deps[1].out_elev==3.0f); CHECK(h.deps[1].out_cell==0);
  CHECK(h.deps[2].out_elev==4.0f); CHECK(h.deps[2].out_cell==4);
  CHECK(h.deps[1].dep_vol==doctest::Approx(2.0));
  CHECK(h.deps[2].dep_vol==doctest::Approx(2.0));
  CHECK(h.cell_leaves_by==Kinds{none, none, none, none, none, S});
  CHECK(h.spill_leaves_by==Kinds{none, B, S});
}

TEST_CASE("D. A flat that reaches an exit at its own level drains by it"){
  // A pit of the flat taken first would make a depression of no depth
  const auto h = dh::GetNetworkDepressionHierarchy(row_of({2,2,2}, Exit{}, Exit{B,2.0f}));
  CHECK(h.deps.size()==1);
  CHECK(h.receiver==Cells{1, 2, DRAINS_OUT});
}

TEST_CASE("D. An exit at a flat's own level is ground at that level: the flat goes with lower ground beside it"){
  for(int turned=0;turned<2;turned++){
    CAPTURE(turned);
    const auto h = turned ? dh::GetNetworkDepressionHierarchy(row_of({2,5,5,5,5}, Exit{S,0.0f}, Exit{B,5.0f}))
                          : dh::GetNetworkDepressionHierarchy(row_of({5,5,5,5,2}, Exit{B,5.0f}, Exit{S,0.0f}));
    CHECK(h.deps.size()==1);
    CHECK(h.cell_leaves_by==Kinds{S,S,S,S,S});
  }
  // A pond beside the flat holds nothing back: its water has an exit at the level of its sill
  const auto h = dh::GetNetworkDepressionHierarchy(row_of({5,5,5,2,9}, Exit{B,5.0f}, Exit{}));
  REQUIRE(h.deps.size()==2);
  CHECK(h.label==Labels{1,1,1,1,1});
  CHECK(h.deps[1].out_elev==5);
  CHECK(h.spill_leaves_by[1]==B);
}

// ---- E. ties between sills ----

// Both ways round, so that a choice by position cannot pass
static void spills_by(std::vector<float> z, const Exit left, const Exit right, const dh::exit_kind_t kind){
  for(int turned=0;turned<2;turned++){
    CAPTURE(turned);
    const auto h = turned ? dh::GetNetworkDepressionHierarchy(row_of(std::vector<float>(z.rbegin(),z.rend()), right, left))
                          : dh::GetNetworkDepressionHierarchy(row_of(z, left, right));
    REQUIRE(h.deps.size()==2);
    CHECK(h.spill_leaves_by[1]==kind);
  }
}

TEST_CASE("E. One rim cell, two drainages below it: the spill goes to the lower (the Minneopa case)"){
  // One lake (the 1, ringed by walls at 9 m) with one rim cell, the 5. From it the ground falls to a pond on either side,
  // at 4 m and at 3 m, and each pond spills to its own exit, at 4.5 m and at 4.4 m. So the two crossings are at one cell
  // and one elevation, and lead into two depressions that already have their way out.
  //     y 0     9    1    9
  //     y 1     9    5    9
  //     y 2     4    9    3
  //     y 3    4.5   9   4.4
  for(const bool turned : {false,true}){
    CAPTURE(turned);
    dh::ListedCells cells;
    const std::vector<std::array<float,3>> rows = {{9,1,9},{9,5,9},{4,9,3},{4.5f,9,4.4f}};
    for(int j=0;j<4;j++) for(int i=0;i<3;i++){
      cells.x.push_back(i); cells.y.push_back(j); cells.elevation.push_back(rows[j][turned ? 2-i : i]);
      cells.area.push_back(1); cells.ocean.push_back(0);
    }
    const auto h = dh::GetNetworkDepressionHierarchy(dh::NetworkOfCells(cells, [&](int x,int y,float){
      if(y!=4 || x==1) return Exit{};
      return (x<=0)!=turned ? Exit{B,0.0f} : Exit{S,0.0f}; }));
    REQUIRE(h.deps.size()==4);
    const auto lake = h.label[1];
    CHECK(h.deps[lake].out_cell==4);
    CHECK(h.deps[lake].ocean_parent);
    const auto pond = h.deps[lake].geolink;
    CHECK(h.deps[pond].pit_elev==3.0f);
    CHECK(h.deps[lake].parent==pond);
    CHECK(h.spill_leaves_by[lake]==none);   // through the pond, not straight to the outside
    CHECK(h.spill_leaves_by[pond]==S);
  }
}

TEST_CASE("E. Each full depression takes its own best way out, whatever its neighbors do"){
  // The lake on the 1 owns the 5, its only way out, with a pond on either side of it. The pond on the 3 already spills to
  // the outside, at 4 m. The pond on the 4 has no way out but over the same 5, into the lake, where the ground beyond is
  // the 1: lower than anything the lake itself can reach. That is the pond's choice. The lake's is the pond on the 3.
  //     y 0     9    1    9
  //     y 1     9    5    9
  //     y 2     4    9    3
  //     y 3     9    9    4
  for(const bool turned : {false,true}){
    CAPTURE(turned);
    dh::ListedCells cells;
    const std::vector<std::array<float,3>> rows = {{9,1,9},{9,5,9},{4,9,3},{9,9,4}};
    for(int j=0;j<4;j++) for(int i=0;i<3;i++){
      cells.x.push_back(i); cells.y.push_back(j); cells.elevation.push_back(rows[j][turned ? 2-i : i]);
      cells.area.push_back(1); cells.ocean.push_back(0);
    }
    const auto h = dh::GetNetworkDepressionHierarchy(dh::NetworkOfCells(cells, [&](int x,int y,float){
      return y==4 && x==(turned ? -1 : 3) ? Exit{S,0.0f} : Exit{}; }));
    REQUIRE(h.deps.size()==4);                                     // nothing merges
    const auto lake=h.label[1], shut=h.label[turned ? 8 : 6], open=h.label[turned ? 6 : 8];
    CHECK(h.deps[lake].out_elev==5.0f);
    CHECK(h.deps[lake].geolink==open);
    CHECK(h.deps[shut].out_elev==5.0f);
    CHECK(h.deps[shut].geolink==lake);
    CHECK(h.deps[shut].ocean_parent);
  }
}

TEST_CASE("E. Where the box ends does not decide a spill, though the land beyond both rims runs off its edge"){
  // Beyond the left rim the ground is higher than beyond the right one, but falls further to a distant edge
  const auto ground = [](int x){ return x==0 ? 3.0f : x==-1 || x==1 ? 6.0f : x<0 ? 5.0f+0.10f*(x+2) : 4.8f-0.05f*(x-2); };
  for(const int left : {5,20}) for(const int right : {5,20}){
    CAPTURE(left); CAPTURE(right);
    std::vector<float> z; for(int x=-left;x<=right;x++) z.push_back(ground(x));
    const auto h = dh::GetNetworkDepressionHierarchy(row_of(z, Exit{S,z.front()}, Exit{B,z.back()}));
    REQUIRE(h.deps.size()==2);
    CHECK(h.spill_leaves_by[1]==B);
  }
}

TEST_CASE("E. Two rim cells of one height, one of them the neighbor's"){
  // 2 [6] 5 4 3 [6] 4. The left 6 belongs to the 2 outside; beyond it the ground falls to 2 m. The right 6 belongs to the
  // lake; beyond it the ground falls to 4 m. The lower of the two cells that touch is the lake's own 5 on the left, so
  // comparing that with the 4 on the right sends the water the wrong way.
  spills_by({2,6,5,4,3,6,4}, Exit{S,0.0f}, Exit{B,0.0f}, S);
  // And the other way about, with the right-hand ground the lower
  spills_by({3,6,5,4,3.5,6,2}, Exit{S,0.0f}, Exit{B,0.0f}, B);
}

TEST_CASE("E. A sill two cells wide: the ground beyond is where the far cell's water runs"){
  // 1 [6 6] 5 3 5 [6] 4: beyond the two cells on the left is the 1
  spills_by({1,6,6,5,3,5,6,4}, Exit{S,0.0f}, Exit{B,0.0f}, S);
}

TEST_CASE("E. A flat rim is one place: the ground beyond it is the lowest beside it, however wide it is"){
  for(int wide=1;wide<=6;wide++){
    CAPTURE(wide);
    std::vector<float> z{1}; z.insert(z.end(), wide, 6.0f); z.insert(z.end(), {3,6,4});   // 1 m beyond the wide rim, 4 m beyond the other
    spills_by(z, Exit{S,0.0f}, Exit{B,0.0f}, S);
  }
}

TEST_CASE("E. Where the ground ties, position decides, by the same rule at saddles and flats: the lower cell number"){
  // The two sides differ in their pits alone, which must not matter. Turned round, the lower number is still the left.
  for(int turned=0;turned<2;turned++){
    CAPTURE(turned);
    const auto in_order = [&](std::vector<float> z){ if(turned) std::reverse(z.begin(),z.end()); return z; };
    const auto lake = dh::GetNetworkDepressionHierarchy(row_of(in_order({9,1,5,6,3,6,5,2,9}), Exit{S,0.0f}, Exit{B,0.0f}));
    CHECK(lake.deps[lake.label[4]].geolink==lake.label[2]);
    const auto flat = dh::GetNetworkDepressionHierarchy(row_of(in_order({9,1,4,6,6,6,6,6,4,2,9}), Exit{S,0.0f}, Exit{B,0.0f}));
    for(int c=4;c<=6;c++) CHECK(flat.label[c]==flat.label[2]);
  }
}

TEST_CASE("E. Two ways out over one rim cell: the cell just beyond decides, and not the pit"){
  // 0: a lake at 3 m. 1: its rim, 6 m. 2 and 3: beyond it, 5 m each. Cell 2 leads to the pit at cell 5 and 3 to the one at 4.
  dh::SurfaceNetwork net;
  net.elevation  = {3,6,5,5,1,1};
  net.area       = {1,1,1,1,1,1};
  net.ocean      = {0,0,0,0,0,0};
  net.exit_kind  = {none,none,none,none,B,S};
  net.exit_level = {0,0,0,0,9,9};
  const std::vector<Cells> beside = {{1},{0,2,3},{1,5},{1,4},{3},{2}};
  net.first = {0};
  for(const auto &b : beside){ net.neighbor.insert(net.neighbor.end(), b.begin(), b.end()); net.first.push_back(net.neighbor.size()); }
  const auto h = dh::GetNetworkDepressionHierarchy(net);
  CHECK(h.deps[h.label[0]].out_cell==1);
  CHECK(h.deps[h.label[0]].geolink==h.label[2]);
}

TEST_CASE("E. How the leaves are numbered does not decide which leaf a spill goes into"){
  // Leaves 1 and 2 merge at 1 m. At 5 m the merged one, B, and C spill in a ring: the merged one into B, B into C, C into
  // the merged one. Its two leaves cross onto B's rim cell (100) alike, so their two outlets are equal in every key of the
  // sill. B merges with it and goes back over that sill, into one of the two leaves: the one whose pit is farther north.
  // It used to be the one with the lower label.
  using Sill = dh::Sill<float,dh::flat_c_idx>;
  for(const bool swapped : {false, true}){
    CAPTURE(swapped);
    const dh::dh_label_t L1 = swapped ? 2 : 1, L2 = swapped ? 1 : 2, B = 3, C = 4;
    std::vector<dh::Depression<float>> deps(5);
    deps[0].pit_elev = -std::numeric_limits<float>::infinity();
    deps[L1].pit_cell = 70; deps[L2].pit_cell = 60; deps[B].pit_cell = 110; deps[C].pit_cell = 210;
    for(dh::dh_label_t d=1;d<5;d++){ deps[d].pit_elev = 0; deps[d].dep_label = d; }
    std::vector<dh::Outlet<float>> outlets = {
      {L1, L2, Sill{1, 0, 65, 64}}, {L2, L1, Sill{1, 0, 65, 66}},
      {L1, B,  Sill{5, 0, 100, 100}}, {L2, B, Sill{5, 0, 100, 100}},        // equal
      {B,  L1, Sill{5, 1, 100,  99}}, {B, L2, Sill{5, 1, 100, 101}},
      {B,  C,  Sill{5, 0, 200, 200}}, {C, B,  Sill{5, 1, 200, 199}},
      {C,  L1, Sill{5, 0, 300, 300}}, {L1, C, Sill{5, 1, 300, 301}},
      {L1, OCEAN, Sill{9, 0, 400, 400}}};
    dh::ConstructHierarchy(deps, outlets);
    REQUIRE(deps[B].lchild==NO_VALUE);
    REQUIRE(deps[B].out_cell==100);                       // back over the merged one's sill
    CHECK(deps[deps[B].geolink].pit_cell==60);
  }
}

TEST_CASE("E. Exits: the ground beyond is the exit's level"){
  spills_by({6,3,6}, Exit{S,1.0f}, Exit{B,2.0f}, S);
  spills_by({6,3,6}, Exit{S,2.0f}, Exit{B,1.0f}, B);
  // An exit whose level is above its cell's ground: beyond it is that level, not the lake's own floor at the 2
  spills_by({2,1,6,4}, Exit{B,6.0f}, Exit{S,0.0f}, S);
  // Exits that agree in level too: the first by position. Only the cell number is left to choose by.
  const auto h = dh::GetNetworkDepressionHierarchy(row_of({6,3,6}, Exit{B,1.0f}, Exit{S,1.0f}));
  CHECK(h.deps[1].out_cell==0);
  CHECK(h.spill_leaves_by[1]==B);
}

TEST_CASE("E. The exit that a spill leaves by is that of the crossing it takes"){
  // The lake on the 3 owns the 6 beside it, at (1,1). From there it can go on over the second 6, which runs down to 1 m
  // and the sea, or to the 5, which runs out over the boundary. It goes to the 1. The lowest cell that touches the sill is
  // the 5, so an exit looked up afterwards from the sill's neighbors would be the wrong one.
  //     y 0     9   3   9   9
  //     y 1     9   6   6   1
  //     y 2     5   9   9   9
  dh::ListedCells cells;
  for(int c=0;c<12;c++){ cells.x.push_back(c%4); cells.y.push_back(c/4); }
  cells.elevation={9,3,9,9, 9,6,6,1, 5,9,9,9}; cells.area.assign(12,1.0); cells.ocean.assign(12,0);
  const auto h = dh::GetNetworkDepressionHierarchy(dh::NetworkOfCells(cells, [](int x,int y,float){
    return x==4 && y==1 ? Exit{S,0.0f} : x==-1 && y==2 ? Exit{B,0.0f} : Exit{}; }));
  REQUIRE(h.deps.size()==2);
  CHECK(h.deps[1].out_elev==6.0f);
  CHECK(h.deps[1].out_cell==5);
  CHECK(h.label[5]==1);
  CHECK(h.spill_leaves_by[1]==S);
}

// ---- F. the same terrain in boxes of different margins ----

// Ground without end, in whole meters, so that sills tie everywhere: what a cell at (x,y) stands at does not depend on the
// box. Hashed, not periodic.
static float endless_ground(int x, int y){
  std::uint32_t h = (std::uint32_t)(x+1000)*73856093u ^ (std::uint32_t)(y+1000)*19349663u;
  h ^= h>>13; h *= 0x5bd1e995u; h ^= h>>15;
  return 10.0f + (float)(h%7) + (float)((x+y)/16);
}
constexpr int CORE = 48;   // the terrain under test: a square of CORE x CORE cells at (0,0), with a moat around it
static bool in_core(int x,int y){ return x>=0 && y>=0 && x<CORE && y<CORE; }
static bool in_moat(int x,int y){ return !in_core(x,y) && x>=-2 && y>=-2 && x<CORE+2 && y<CORE+2; }

struct Fate {
  dh::exit_kind_t runoff;                                                  // how what falls on the cell leaves in the end
  std::vector<std::tuple<int,int,int,int,float,double,unsigned>> chain;    // its depressions, leaf to outside: pit x y, sill x y, elevation, volume, cells
  int rx, ry;                                                              // its receiver
  bool operator==(const Fate &) const = default;
};

static std::vector<Fate> fates_in_box(int left,int right,int up,int down, std::size_t &pits, std::size_t &ties){
  dh::ListedCells cells;
  for(int y=-up;y<CORE+down;y++) for(int x=-left;x<CORE+right;x++){
    if(in_moat(x,y)) continue;
    cells.x.push_back(x); cells.y.push_back(y); cells.elevation.push_back(endless_ground(x,y));
    cells.area.push_back(1.0+0.01*(y+200)); cells.ocean.push_back(0);
  }
  const auto X=cells.x, Y=cells.y;
  // The moat is sea on the core's right and below it, and a boundary on its left and above it. The box's edge is a boundary.
  const auto h = dh::GetNetworkDepressionHierarchy(dh::NetworkOfCells(cells, [](int x,int y,float ground){
    return in_moat(x,y) && (x>=CORE || y>=CORE) ? Exit{S,0.0f} : Exit{B,ground}; }));
  pits=0; for(const auto &d : h.deps) pits += d.lchild==NO_VALUE;

  std::vector<Fate> fates;
  std::set<std::pair<float,dh::NetworkCell>> sills; ties=0;
  for(std::size_t c=0;c<X.size();c++){
    if(!in_core(X[c],Y[c])) continue;
    Fate f{none,{},-999,-999};
    if(h.receiver[c]<DRAINS_OUT){ f.rx=X[h.receiver[c]]; f.ry=Y[h.receiver[c]]; }
    if(h.label[c]==OCEAN) f.runoff=h.cell_leaves_by[c];
    for(auto d=h.label[c]; d!=OCEAN; ){
      const auto &dep=h.deps[d];
      f.chain.push_back({X[dep.pit_cell],Y[dep.pit_cell],X[dep.out_cell],Y[dep.out_cell],dep.out_elev,dep.dep_vol,dep.cell_count});
      f.runoff=h.spill_leaves_by[d];
      d=dep.parent;
    }
    fates.push_back(f);
  }
  std::set<float> seen;
  for(std::size_t d=1;d<h.deps.size();d++)
    if(in_core(X[h.deps[d].pit_cell],Y[h.deps[d].pit_cell]) && !seen.insert(h.deps[d].out_elev).second) ties++;
  return fates;
}

TEST_CASE("F. The same terrain in boxes of different margins has the same hierarchy"){
  const std::vector<std::array<int,4>> margins = {
    {20,20,20,20},{100,20,20,20},{20,100,20,20},{20,20,100,20},{20,20,20,100},{100,100,100,100},
    {40,60,80,100},{100,80,60,40},{33,71,20,95},{57,24,88,39},{21,21,22,23},{60,60,60,60}};
  std::set<std::size_t> pit_counts;
  std::vector<Fate> first;
  for(const auto &m : margins){
    CAPTURE(m[0]); CAPTURE(m[1]); CAPTURE(m[2]); CAPTURE(m[3]);
    std::size_t pits, ties;
    const auto fates = fates_in_box(m[0],m[1],m[2],m[3],pits,ties);
    REQUIRE(fates.size()==(std::size_t)CORE*CORE);
    pit_counts.insert(pits);
    CHECK(ties>50);                                   // sills that tie, or nothing is tested
    if(first.empty()){
      first=fates;
      std::set<dh::exit_kind_t> kinds; for(const auto &f : first) kinds.insert(f.runoff);
      CHECK(kinds==std::set<dh::exit_kind_t>{S,B});   // both ways out are in use, and every cell has one
      continue;
    }
    std::size_t differ=0, other_exit=0;
    for(std::size_t c=0;c<first.size();c++){ differ += !(fates[c]==first[c]); other_exit += fates[c].runoff!=first[c].runoff; }
    CHECK(differ==0);
    CHECK(other_exit==0);
  }
  CHECK(pit_counts.size()>=10);                       // the boxes do hold different numbers of pits
}

TEST_CASE("E. Every depression leaves by the best of all its ways out, found by brute force"){
  // Whole-meter ground, 7 to 60 levels, so that sills tie everywhere. For each depression, every pair of touching cells
  // with one inside it and one outside is a way out, and so is every exit inside it. None may be better than the one it has.
  std::size_t ways_tied=0, looked_at=0, merged_other=0, merged=0;
  for(int seed=0;seed<40;seed++){
    CAPTURE(seed);
    const int N=40, levels=std::array<int,4>{7,15,30,60}[seed%4];
    dh::ListedCells cells;
    for(int y=0;y<N;y++) for(int x=0;x<N;x++){
      std::uint32_t k=(std::uint32_t)(x+1)*73856093u ^ (std::uint32_t)(y+1)*19349663u ^ (std::uint32_t)(seed+1)*83492791u;
      k^=k>>13; k*=0x5bd1e995u; k^=k>>15;
      cells.x.push_back(x); cells.y.push_back(y); cells.elevation.push_back(1+k%levels); cells.area.push_back(1); cells.ocean.push_back(0);
    }
    const auto net = dh::NetworkOfCells(cells, [&](int x,int y,float g){ return x<0 && y<N/2 ? Exit{S,0.0f} : x==N && y>N/2 ? Exit{B,g} : Exit{}; });
    const auto h   = dh::GetNetworkDepressionHierarchy(net);
    const auto &z  = net.elevation;
    // The lowest ground beside the flat that a cell is in, looked for cell by cell; the cell's lowest neighbor if it is in none
    const auto runs_to = [&](std::size_t c0){
      const auto beside = [&](std::size_t c){
        float low = net.exit_kind[c]!=none ? std::min(z[c],net.exit_level[c]) : z[c];
        for(const auto b : net.neighbors_of(c)) low=std::min(low,z[b]);
        return low;
      };
      float low = beside(c0);
      if(low<z[c0]) return low;
      std::set<std::size_t> flat{c0}; std::vector<std::size_t> look{c0};
      while(!look.empty()){
        const auto c=look.back(); look.pop_back();
        for(const auto b : net.neighbors_of(c)) if(z[b]==z[c]){
          const float beside_b = beside(b);
          low = std::min(low, beside_b);
          if(!(beside_b<z[b]) && flat.insert(b).second) look.push_back(b);
        }
      }
      return low;
    };

    // Way out: sill, ground beyond, sill cell; and the leaf it leads into
    using Way = std::tuple<float,float,dh::NetworkCell>;
    std::vector<std::set<std::pair<Way,dh::dh_label_t>>> ways(h.deps.size());
    const auto add = [&](std::size_t from_cell, dh::dh_label_t to_leaf, const Way &w){
      std::set<dh::dh_label_t> above;                              // the depressions that also hold the far cell
      for(auto d=to_leaf; d!=OCEAN; d=h.deps[d].parent){ above.insert(d); if(h.deps[d].ocean_parent) break; }
      for(auto d=h.label[from_cell]; d!=OCEAN && !above.count(d); d=h.deps[d].parent){ ways[d].insert({w,to_leaf}); if(h.deps[d].ocean_parent) break; }
    };
    for(std::size_t c=0;c<z.size();c++){
      if(net.exit_kind[c]!=none) add(c, OCEAN, {std::max(z[c],net.exit_level[c]), net.exit_level[c], c});
      for(const auto b : net.neighbors_of(c))
        if(h.label[b]!=h.label[c])
          add(c, h.label[b], z[c]>z[b] ? Way{z[c],z[b],c} : Way{z[b],runs_to(b), z[c]==z[b] ? std::min<dh::NetworkCell>(c,b) : b});
    }
    for(std::size_t d=1;d<h.deps.size();d++){
      const auto &dep=h.deps[d];
      REQUIRE(!ways[d].empty());
      const auto &best = ways[d].begin()->first;
      looked_at++;
      CHECK(dep.out_elev==std::get<0>(best));                      // the lowest sill, always
      const bool takes_best = dep.out_cell==std::get<2>(best) && ways[d].count({best,dep.geolink});
      if(dep.ocean_parent) CHECK(takes_best);
      else { merged++; merged_other+=!takes_best; }                // see below
      ways_tied += ways[d].size()>1 && std::get<0>(std::next(ways[d].begin())->first)==dep.out_elev;
    }
  }
  CHECK(looked_at>1000);
  CHECK(ways_tied>looked_at/4);
  // Where the water of three or more depressions goes round among them, a binary tree can give only one of a merging pair
  // its own best way; the other goes to its sibling. This must stay rare.
  MESSAGE("merged depressions: " << merged << ", of which paired otherwise than by their own best way: " << merged_other);
  CHECK(merged_other*20<merged);
}

// ---- G ----

TEST_CASE("G. What is refused"){
  SUBCASE("water with nowhere to go"){
    auto net = outline(Exit{});
    net.exit_kind.assign(net.cells(), none);
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("a piece with no way out beside one that has it"){
    // Without the neck (cell 7) the left side has none
    auto net = outline(Exit{});
    Cells kept; std::vector<std::size_t> first={0};
    for(std::size_t c=0;c<net.cells();c++){
      for(const auto b : net.neighbors_of(c)) if(c!=7 && b!=7) kept.push_back(b);
      first.push_back(kept.size());
    }
    net.neighbor=kept; net.first=first;
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("a connection written at one end only"){
    auto net = outline(Exit{});
    net.neighbor[net.first[7]] = 9;   // the neck names (6,2), two columns away, in place of cell 6
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("a neighbor that does not exist"){
    auto net = outline(Exit{});
    net.neighbor[0] = 15;
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("a neighbor list that ends before it starts"){
    auto net = outline(Exit{});
    std::swap(net.first[3], net.first[4]);
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("arrays of different lengths"){
    auto net = outline(Exit{});
    net.area.pop_back();
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("ground that is not a number"){
    auto net = outline(Exit{});
    net.elevation[3] = std::nanf("");
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("ground that is not a number, in a raster"){
    // Land (7), or an ocean cell beside land (6): the flood reads both. An ocean cell away from the land (0) is never read.
    for(const float not_a_number : {std::nanf(""), -std::nanf("")}) for(const int where : {7, 6, 0}){
      CAPTURE(where);
      const int nx=5, ny=3;
      rd::Array2D<float>          dem  (nx, ny, 5);
      rd::Array2D<dh::dh_label_t> label(nx, ny, dh::NO_DEP);
      rd::Array2D<rd::flowdir_t>  fd   (nx, ny, rd::NO_FLOW);
      for(const int c : {0, 5, 10}){ dem(c)=0; label(c)=OCEAN; }       // two columns of sea: cells 0, 5, 10 do not touch land
      for(const int c : {1, 6, 11}){ dem(c)=0; label(c)=OCEAN; }
      dem(7)=3;
      dem(where)=not_a_number;
      if(where==0) CHECK_NOTHROW(dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem, label, fd));
      else         CHECK_THROWS (dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem, label, fd));
    }
  }
  SUBCASE("a label that is not allowed, in a raster: refused in a way that the caller can catch"){
    // Thrown from inside a parallel loop it ended the program instead, where the build has OpenMP
    rd::Array2D<float>          dem  (40, 40, 5);
    rd::Array2D<dh::dh_label_t> label(40, 40, dh::NO_DEP);
    rd::Array2D<rd::flowdir_t>  fd   (40, 40, rd::NO_FLOW);
    label(0)=OCEAN;
    label(900)=7;
    CHECK_THROWS(dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem, label, fd));
  }
  SUBCASE("ocean cells, and no kind of exit for them"){
    auto net = outline(Exit{});
    net.ocean[4] = 1;
    CHECK_THROWS(dh::GetNetworkDepressionHierarchy(net));
    net.ocean_kind = S;
    CHECK_NOTHROW(dh::GetNetworkDepressionHierarchy(net));
  }
  SUBCASE("cells out of the raster's order"){
    dh::ListedCells cells{{1, 0}, {0, 0}, {1.0f, 2.0f}, {1.0, 1.0}, {0, 0}};
    CHECK_THROWS(dh::NetworkOfCells(cells, [](int,int,float){ return Exit{S,0.0f}; }));
  }
  SUBCASE("a caller of NetworkOfPlaces can ask whether its cells are numbered by position"){
    using Places = std::vector<std::pair<int,int>>;                      // column, row
    const auto by_position = [](const Places &p){ return dh::NumberedNorthThenWest(p.size(), [&](std::size_t c){ return p[c]; }); };
    CHECK( by_position({{3,0}, {5,0}, {0,1}, {1,1}, {0,4}}));            // rows from the north, each from the west; gaps do not matter
    CHECK(!by_position({{5,0}, {3,0}, {0,1}}));                          // a row from the east
    CHECK(!by_position({{0,1}, {0,0}}));                                 // rows from the south
    CHECK(!by_position({{0,0}, {0,0}}));                                 // a place twice
    CHECK( by_position({}));
  }
}

TEST_CASE("G. A caller's own fields travel with the records"){
  struct Lake : dh::NetworkDepression { double wtd_vol=7; bool is_full=false; };
  auto h = dh::GetNetworkDepressionHierarchy<Lake>(outline(Exit{}));
  REQUIRE(h.deps.size()==6);
  h.deps[5].is_full = true;
  CHECK(h.deps[5].wtd_vol==7);
  CHECK(h.deps[5].dep_vol==doctest::Approx(69.25));
}

// ---- H. flats ----

// A map in rows of one-digit elevations; '~' is ocean, at `sea`. As a raster and as a network, which must agree.
struct Labeled { std::vector<dh::Depression<float>> deps; Labels label; int nx; };
static Labeled flood_raster(const Raster &r){
  std::size_t merged=0, through=0;
  raster_as_network<rd::Topology::D8>(r, merged, through);
  rd::Array2D<float>          dem  (r.nx, r.ny);
  rd::Array2D<dh::dh_label_t> label(r.nx, r.ny, dh::NO_DEP);
  rd::Array2D<rd::flowdir_t>  fd   (r.nx, r.ny, rd::NO_FLOW);
  for(unsigned i=0;i<dem.size();i++){ dem(i)=r.z[i]; if(r.sea[i]) label(i)=OCEAN; }
  Labeled out{dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem, label, fd), {}, r.nx};
  for(unsigned i=0;i<dem.size();i++) out.label.push_back(label(i));
  return out;
}
static Labeled flood_map(const std::vector<std::string> &rows, const float sea=0){
  Raster r; r.name="map"; r.nx=(int)rows[0].size(); r.ny=(int)rows.size();
  for(const auto &row : rows) for(const char ch : row){ r.sea.push_back(ch=='~'); r.z.push_back(ch=='~' ? sea : (float)(ch-'0')); }
  return flood_raster(r);
}

// Each way that a map can be turned and mirrored, so that a choice by position cannot pass
static std::vector<std::vector<std::string>> all_ways_round(std::vector<std::string> m){
  std::vector<std::vector<std::string>> all;
  for(int mirrored=0;mirrored<2;mirrored++){
    for(int turn=0;turn<4;turn++){
      all.push_back(m);
      std::vector<std::string> t(m[0].size(), std::string(m.size(),' '));
      for(std::size_t y=0;y<m.size();y++) for(std::size_t x=0;x<m[0].size();x++) t[x][m.size()-1-y]=m[y][x];
      m=t;
    }
    for(auto &row : m) std::reverse(row.begin(), row.end());
  }
  return all;
}

TEST_CASE("H. A flat that drains at one end makes no depression, whichever end that is"){
  for(const auto &m : all_ways_round({"~55559"})){
    const auto h = flood_map(m);
    CHECK(h.deps.size()==1);
    CHECK(h.label==Labels(6, OCEAN));
  }
}

TEST_CASE("H. A flat that nothing reaches is one depression, with depth"){
  for(const auto &m : all_ways_round({"~~~~~~","~7777~","~7557~","~7557~","~7777~","~~~~~~"})){
    const auto h = flood_map(m);
    REQUIRE(h.deps.size()==2);
    CHECK(h.deps[1].pit_elev==5);
    CHECK(h.deps[1].out_elev==7);
  }
}

TEST_CASE("H. A plain between a pond and the sea goes with the sea, whichever way round"){
  // The sea reaches the plain's rim from 0 m and the pond reaches the ground around it from 3 m. The rim, from the lower
  // ground, is taken first and spreads over what is not yet claimed: all but the pond and the cells beside it.
  const std::vector<std::string> plain = {"~~~~~~~~","~555555~","~555555~","~555555~","~555355~","~555555~","~555555~","~~~~~~~~"};
  for(const auto &m : all_ways_round(plain)){
    const auto h = flood_map(m);
    REQUIRE(h.deps.size()==2);
    const auto pond = (int)h.deps[1].pit_cell;
    for(int y=0;y<8;y++) for(int x=0;x<8;x++)
      CHECK(h.label[y*8+x]==(std::abs(x-pond%8)<=1 && std::abs(y-pond/8)<=1 ? 1u : OCEAN));
  }
}

TEST_CASE("H. A plain that two ponds reach goes with the lower"){
  // The walls keep the sea off. Both ponds spill over the plain, at 5 m.
  for(const auto &m : all_ways_round({"9999999999","9155555539","9999999999","~~~~~~~~~~"})){
    const auto h = flood_map(m);
    std::array<int,10> cells{};                  // by the elevation of the pit
    std::size_t leaves=0;
    for(std::size_t d=1;d<h.deps.size();d++) leaves += h.deps[d].lchild==NO_VALUE;
    REQUIRE(leaves==2);
    const auto flat = [&](std::size_t c){ return m[c/h.nx][c%h.nx]=='5'; };
    for(std::size_t c=0;c<h.label.size();c++) if(flat(c)) cells[(int)h.deps[h.label[c]].pit_elev]++;
    CHECK(cells[1]==5);
    CHECK(cells[3]==1);                          // only the cell beside it
  }
}

TEST_CASE("H. Land at the level of the sea beside it"){
  SUBCASE("drains to it, and holds nothing"){
    for(const auto &m : all_ways_round({"~0009"})){
      const auto h = flood_map(m);
      CHECK(h.deps.size()==1);
    }
  }
  SUBCASE("goes with a hollow that reaches it"){
    for(const auto &m : all_ways_round({"~55529"})){
      const auto h = flood_map(m, 5);
      REQUIRE(h.deps.size()==2);
      CHECK(std::count(h.label.begin(), h.label.end(), 1u)==5);
    }
  }
}

TEST_CASE("H. Negative zero is zero: a flat of both is one flat"){
  // Rounding gives -0.0 (numpy rounds -0.04 to it). The flat at 0 m has lower ground beside it, at -1 m, and drains there.
  // With a key of its own in the queue, the cell at -0.0 was taken before the flood had reached its flat, and became a
  // depression without depth.
  for(const float zero : {0.0f, -0.0f}){
    Raster r; r.name="zeros"; r.nx=5; r.ny=1;
    r.z={-5, -1, 0.0f, zero, 3}; r.sea={1, 0, 0, 0, 0};
    const auto h = flood_raster(r);
    CHECK(h.deps.size()==1);
    CHECK(h.label==Labels(5, OCEAN));
  }
}

TEST_CASE("H. No depression is without depth, on ground that is mostly flats"){
  // Whole-meter ground, 2 to 5 levels, ocean cells at any of them, and exits at and between them
  std::size_t leaves=0, flats_reached=0;
  for(int seed=0;seed<200;seed++){
    CAPTURE(seed);
    const int N=25, levels=2+seed%4;
    dh::ListedCells cells;
    const auto draw = [&](int x,int y,std::uint32_t salt){
      std::uint32_t k=(std::uint32_t)(x+3)*73856093u ^ (std::uint32_t)(y+3)*19349663u ^ (std::uint32_t)(seed+1)*83492791u ^ salt*2654435761u;
      k^=k>>13; k*=0x5bd1e995u; k^=k>>15; return k;
    };
    for(int y=0;y<N;y++) for(int x=0;x<N;x++){
      cells.x.push_back(x); cells.y.push_back(y); cells.elevation.push_back(1+draw(x,y,1)%levels); cells.area.push_back(1);
      cells.ocean.push_back(draw(x,y,2)%80==0);
    }
    auto net = dh::NetworkOfCells(cells, [&](int x,int y,float g){ return draw(x,y,3)%6==0 ? Exit{B,g-0.5f*(draw(x,y,4)%3)} : Exit{}; });
    net.ocean_kind=S;
    net.exit_kind[N*N/2]=B; net.exit_level[N*N/2]=1;     // so that there is a way out
    const auto h = dh::GetNetworkDepressionHierarchy(net);
    const auto &z = net.elevation;
    for(std::size_t d=1;d<h.deps.size();d++){
      if(h.deps[d].lchild!=NO_VALUE) continue;
      leaves++;
      CHECK(h.deps[d].out_elev>h.deps[d].pit_elev);
    }
    for(std::size_t c=0;c<z.size();c++)
      flats_reached += h.receiver[c]<DRAINS_OUT && z[h.receiver[c]]==z[c]
        && (h.label[c]==OCEAN || h.deps[h.label[c]].pit_elev<z[c]);
  }
  CHECK(leaves>1000);
  CHECK(flats_reached>1000);                             // cells that the flood claimed along a flat it had come to
}

// ---- J ----

TEST_CASE("J. In double precision a raster has the hierarchy that it has in single"){
  // The same ground, which single precision holds exactly: nothing may depend on the type. Rounded to whole meters,
  // to tenths, and not at all; with zero and negative zero among the first.
  std::size_t deps_seen=0, merged=0;
  std::vector<Raster> maps;
  for(const double step : {1.0, 0.1, 0.0}) for(const auto &r : made_up(step, -1000.0f)) maps.push_back(r);
  for(const char *name : {"kerry_test4.dem", "kerry_test10.dem", "kerry_test12.dem", "testdem8.dem", "testdem10.dem"}) maps.push_back(read_asc(name));
  for(const auto &r : maps){
    CAPTURE(r.name);
    REQUIRE(r.nx>0);
    rd::Array2D<float>          dem  (r.nx, r.ny);
    rd::Array2D<double>         dem2 (r.nx, r.ny);
    rd::Array2D<dh::dh_label_t> label(r.nx, r.ny, dh::NO_DEP), label2(r.nx, r.ny, dh::NO_DEP);
    rd::Array2D<rd::flowdir_t>  fd   (r.nx, r.ny, rd::NO_FLOW), fd2  (r.nx, r.ny, rd::NO_FLOW);
    for(unsigned i=0;i<dem.size();i++){
      dem(i) = r.z[i]==0 && i%2 ? -0.0f : r.z[i];
      dem2(i) = dem(i);
      if(r.sea[i]){ label(i)=OCEAN; label2(i)=OCEAN; }
    }
    const auto a = dh::GetDepressionHierarchy<float, rd::Topology::D8>(dem,  label,  fd);
    const auto b = dh::GetDepressionHierarchy<double,rd::Topology::D8>(dem2, label2, fd2);
    REQUIRE(a.size()==b.size());
    for(unsigned i=0;i<dem.size();i++){ REQUIRE(label(i)==label2(i)); REQUIRE(fd(i)==fd2(i)); }
    for(std::size_t d=1;d<a.size();d++){
      CAPTURE(d);
      CHECK(a[d].pit_cell==b[d].pit_cell);   CHECK(a[d].out_cell==b[d].out_cell); CHECK(a[d].parent==b[d].parent);
      CHECK(a[d].odep==b[d].odep);           CHECK(a[d].geolink==b[d].geolink);   CHECK(a[d].lchild==b[d].lchild);
      CHECK(a[d].rchild==b[d].rchild);       CHECK(a[d].ocean_parent==b[d].ocean_parent);
      CHECK((double)a[d].out_elev==b[d].out_elev); CHECK(a[d].cell_count==b[d].cell_count);
      CHECK(a[d].dep_vol==doctest::Approx(b[d].dep_vol).epsilon(1e-6));
      deps_seen++; merged += a[d].lchild!=NO_VALUE;
    }
    const auto order  = dh::CellsInFillingOrder(dem,  label,  a);
    const auto order2 = dh::CellsInFillingOrder(dem2, label2, b);
    CHECK(order.cell==order2.cell); CHECK(order.new_level==order2.new_level);
  }
  CHECK(deps_seen>150);
  CHECK(merged>10);
}

// ---- K ----

TEST_CASE("K. The depression that holds a cell, found by skipping, is the one found a step at a time"){
  // Trees of every shape, from a chain as deep as it has depressions to a bush; sills that do not fall on the way up, with
  // runs of equal ones; and queries at, between, below and above them.
  std::mt19937 rng(5);
  std::size_t queries=0, deepest=0;
  for(int k=0;k<300;k++){
    const std::size_t n = 2+rng()%(k%3==0 ? 4000 : 60);
    std::vector<dh::dh_label_t> parent(n, OCEAN);
    std::vector<float> sill(n, 0);
    const int reach = 1+rng()%(k%2 ? 3 : 200);                 // how far above itself a depression's parent can be
    for(std::size_t d=1;d<n;d++)
      parent[d] = d+1<n && (k%10==0 || rng()%50!=0) ? (dh::dh_label_t)std::min(n-1, d+1+(k%10==0 ? 0 : rng()%reach)) : OCEAN;   // every tenth is one chain
    for(std::size_t d=n; d-->1;)                               // a parent's sill is known before its children's
      sill[d] = parent[d]==OCEAN ? 100.0f+(float)(rng()%50) : sill[parent[d]]-(float)(rng()%3);
    const dh::HolderOfCell<float> holder(parent, sill);
    for(int q=0;q<400;q++){
      const auto leaf = (dh::dh_label_t)(rng()%n);
      const float z = (float)(rng()%400)*0.5f - 60.0f;
      dh::dh_label_t plain = leaf; std::size_t steps=0;
      while(plain!=OCEAN && z>sill[plain]){ plain=parent[plain]; steps++; }
      REQUIRE(holder(leaf, z)==plain);
      queries++; deepest=std::max(deepest, steps);
    }
  }
  CHECK(queries==120000);
  CHECK(deepest>1000);                                         // some of the climbs were long
  CHECK_THROWS(dh::HolderOfCell<float>({OCEAN, OCEAN, 1}, {0, 1, 2}));   // a parent numbered below its child
}

// ---- I ----

// What CellsInFillingOrder promises, checked on any labels and elevations
template<class LeafOf, class ElevationOf>
static std::size_t check_filling_order(const dh::FillingOrder &o, std::size_t cells, std::size_t deps, const LeafOf &leaf_of, const ElevationOf &z){
  REQUIRE(o.first.size()==deps+1);
  REQUIRE(o.new_level.size()==o.cell.size());
  CHECK(o.first.front()==0);
  CHECK(o.first.back()==o.cell.size());
  std::vector<int> times(cells, 0);
  std::size_t groups_of_several=0;
  for(std::size_t d=0;d<deps;d++){
    REQUIRE(o.first[d]<=o.first[d+1]);
    for(std::size_t i=o.first[d];i<o.first[d+1];i++){
      const auto c=o.cell[i];
      times.at(c)++;
      CHECK(leaf_of(c)==d);                                       // in its own leaf
      if(i==o.first[d]){ CHECK(o.new_level[i]==1); continue; }
      const auto before=o.cell[i-1];
      CHECK(!(z(c)<z(before)));                                   // never downward
      CHECK((o.new_level[i]==1)==(z(before)<z(c)));               // a mark exactly where it rises
      if(!o.new_level[i]){ CHECK(before<c); groups_of_several++; } // within a level by position
    }
  }
  for(std::size_t c=0;c<cells;c++) CHECK(times[c]==(leaf_of(c)>0 && leaf_of(c)<deps ? 1 : 0));   // each cell once, the ocean's never
  return groups_of_several;
}

TEST_CASE("I. The cells of each leaf in the order in which water covers them"){
  // Ground in whole meters, so that levels have several cells; as a raster and as a network
  std::size_t leaves=0, groups=0;
  for(const auto &r : made_up(1.0, -1000.0f)){
    CAPTURE(r.name);
    rd::Array2D<float>          dem  (r.nx, r.ny);
    rd::Array2D<dh::dh_label_t> label(r.nx, r.ny, dh::NO_DEP);
    rd::Array2D<rd::flowdir_t>  fd   (r.nx, r.ny, rd::NO_FLOW);
    for(unsigned i=0;i<dem.size();i++){ dem(i)=r.z[i]; if(r.sea[i]) label(i)=OCEAN; }
    const auto deps  = dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem, label, fd);
    const auto order = dh::CellsInFillingOrder(dem, label, deps);
    groups += check_filling_order(order, dem.size(), deps.size(), [&](std::size_t c){ return label(c); }, [&](std::size_t c){ return dem(c); });
    for(std::size_t d=1;d<deps.size();d++){
      const bool leaf = deps[d].lchild==NO_VALUE;
      leaves += leaf;
      if(!leaf){ CHECK(order.first[d]==order.first[d+1]); continue; }   // a merged depression has none of its own
      REQUIRE(order.first[d]<order.first[d+1]);
      CHECK(dem(order.cell[order.first[d]])==deps[d].pit_elev);         // the lowest first
      CHECK(order.cell[order.first[d]]==deps[d].pit_cell);              // and of a flat floor, the pit
    }

    const auto net = dh::NetworkOfRaster(r.nx, r.ny, r.z.data(), std::vector<double>(r.ny,1.0), [&](std::size_t c){ return r.sea[c]!=0; }, S);
    const auto h   = dh::GetNetworkDepressionHierarchy(net);
    const auto as_network = dh::CellsInFillingOrder(net, h);
    CHECK(as_network.cell==order.cell);
    CHECK(as_network.first==order.first);
    CHECK(as_network.new_level==order.new_level);
  }
  CHECK(leaves>30);
  CHECK(groups>100);
}

TEST_CASE("I. A level of several cells is one group, and zero and negative zero are one level"){
  // A basin with a floor of three cells at 0 m, one of them written as -0.0, a bench of two at 2 m, and a rim
  Raster r; r.name="basin"; r.nx=8; r.ny=3;
  r.z = {9, 9, 9,   9,     9,   9, 9, 9,
         9, 2, 0.f, -0.0f, 0.f, 2, 9, 9,
         9, 9, 9,   9,     9,   9, 9, -5};
  r.sea.assign(24, 0); r.sea[23]=1;
  rd::Array2D<float>          dem  (r.nx, r.ny);
  rd::Array2D<dh::dh_label_t> label(r.nx, r.ny, dh::NO_DEP);
  rd::Array2D<rd::flowdir_t>  fd   (r.nx, r.ny, rd::NO_FLOW);
  for(unsigned i=0;i<dem.size();i++){ dem(i)=r.z[i]; if(r.sea[i]) label(i)=OCEAN; }
  const auto deps  = dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem, label, fd);
  REQUIRE(deps.size()==2);
  const auto order = dh::CellsInFillingOrder(dem, label, deps);
  const Cells in_basin(order.cell.begin()+order.first[1], order.cell.begin()+order.first[2]);
  REQUIRE(in_basin.size()>=5);
  CHECK(Cells(in_basin.begin(), in_basin.begin()+5)==Cells{10, 11, 12, 9, 13});                 // the floor, then the bench
  CHECK(std::vector<std::uint8_t>(order.new_level.begin(), order.new_level.begin()+6)==std::vector<std::uint8_t>{1, 0, 0, 1, 0, 1});
}

int main(int argc, char **argv){
  if(argc>1 && argv[1][0]!='-') test_cases_dir=argv[1];
  doctest::Context context(argc, argv);
  return context.run();
}
