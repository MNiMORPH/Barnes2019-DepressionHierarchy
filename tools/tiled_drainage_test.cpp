// tiled_drainage_test -- the depressions that a tiled build gives the cells to (dh_drainage.hpp) are those that the serial
// flood gives them to, cell for cell and pit for pit, however the map is cut.
//
//   A. The DEMs of test_cases.
//   B. Random ground that is mostly flats, in tiles down to one column wide.
//   C. By hand: a flat that winds through every tile and is decided at its far end; a floor that lies across tiles; a
//      depression whose pit is many tiles away.
//
// Built without GDAL. Argument: the folder of test_cases.

#define DOCTEST_CONFIG_IMPLEMENT
#include <doctest.h>

#include "dh_drainage.hpp"

#include <filesystem>
#include <fstream>
#include <random>
#include <string>

namespace rd = richdem;

static std::string test_cases_dir;

struct Map { int W=0, H=0; std::vector<float> z; std::vector<char> sea; };

// Per cell, its leaf depression's pit, or NO_VALUE for the ocean
static std::vector<dh::flat_c_idx> serial_pits(const Map &m){
  rd::Array2D<float> dem(m.W,m.H); rd::Array2D<dh::dh_label_t> label(m.W,m.H,dh::NO_DEP); rd::Array2D<rd::flowdir_t> fd(m.W,m.H,rd::NO_FLOW);
  for(unsigned i=0;i<dem.size();i++){ dem(i)=m.z[i]; if(m.sea[i]) label(i)=dh::OCEAN; }
  dh::DepressionHierarchy<float> deps; std::vector<dh::Outlet<float>> outlets;
  dh::FloodAndAssignDepressions<float,rd::Topology::D8>(dem, label, fd, deps, outlets, true);
  std::vector<dh::flat_c_idx> pits;
  for(unsigned i=0;i<dem.size();i++) pits.push_back(label(i)==dh::OCEAN ? dh::NO_VALUE : deps[label(i)].pit_cell);
  return pits;
}

static std::vector<dh::flat_c_idx> tiled_pits(const Map &m, const std::vector<int> &bounds){
  const auto tiles = DrainTiles(bounds, m.W, m.H, [&](int x,int y){ return m.z[y*m.W+x]; }, [&](int x,int y){ return m.sea[y*m.W+x]!=0; });
  std::vector<dh::flat_c_idx> pit_of{dh::NO_VALUE};
  for(const auto &t: tiles) pit_of.insert(pit_of.end(), t.pits.begin(), t.pits.end());
  std::vector<dh::flat_c_idx> pits(m.z.size());
  for(std::size_t k=0;k<tiles.size();k++) for(int y=0;y<m.H;y++) for(int x=bounds[k];x<bounds[k+1];x++)
    pits[y*m.W+x] = pit_of.at(tiles[k].label_of(x,y));
  return pits;
}

static std::vector<int> every(int width, int W){ std::vector<int> b; for(int x=0;x<W;x+=width) b.push_back(x); b.push_back(W); return b; }

static void check_all_cuts(const Map &m){
  const auto serial = serial_pits(m);
  for(const int width: {1,2,3,7,20,m.W}){ CAPTURE(width); CHECK(tiled_pits(m, every(width,m.W))==serial); }
}

TEST_CASE("A. The DEMs of test_cases"){
  int read=0;
  for(const auto &f: std::filesystem::directory_iterator(test_cases_dir)){
    if(f.path().extension()!=".dem") continue;
    CAPTURE(f.path().string());
    std::ifstream in(f.path()); std::string key; double v, nodata=-9999; Map m;
    for(int i=0;i<6 && in>>key>>v;i++){ if(key=="ncols") m.W=(int)v; if(key=="nrows") m.H=(int)v; if(key=="NODATA_value") nodata=v; }
    while(in>>v){ m.z.push_back((float)v); m.sea.push_back(v==nodata || v==0); }
    REQUIRE(m.z.size()==(std::size_t)m.W*m.H);
    check_all_cuts(m);
    read++;
  }
  CHECK(read>=30);
}

TEST_CASE("B. Random ground that is mostly flats, cut at random"){
  std::mt19937 rng(7);
  std::size_t crossing=0;                                // cells whose pit is in another tile
  for(int k=0;k<4000;k++){
    CAPTURE(k);
    Map m; m.W=2+rng()%30; m.H=1+rng()%25;
    const int levels=1+rng()%7, sea=5+rng()%60, block=1+rng()%5;
    std::vector<float> ground(1000); for(auto &g: ground) g=(float)(rng()%levels);
    for(int y=0;y<m.H;y++) for(int x=0;x<m.W;x++){ m.z.push_back(ground[(y/block)*31+x/block]+(rng()%9==0)); m.sea.push_back(rng()%sea==0); }
    std::vector<int> bounds{0}; for(int x=1;x<m.W;x++) if(rng()%5==0) bounds.push_back(x); bounds.push_back(m.W);
    const auto serial=serial_pits(m), tiled=tiled_pits(m,bounds);
    CHECK(serial==tiled);
    const auto tile_of=[&](int x){ return std::upper_bound(bounds.begin(),bounds.end(),x)-bounds.begin(); };
    for(std::size_t c=0;c<serial.size();c++) crossing += serial[c]!=dh::NO_VALUE && tile_of(serial[c]%m.W)!=tile_of((int)(c%m.W));
  }
  CHECK(crossing>100000);
}

static Map drawn(const std::vector<std::string> &rows){   // digits are elevations, '~' the ocean at 0 m
  Map m; m.W=(int)rows[0].size(); m.H=(int)rows.size();
  for(const auto &r: rows) for(const char ch: r){ m.sea.push_back(ch=='~'); m.z.push_back(ch=='~' ? 0 : (float)(ch-'0')); }
  return m;
}

TEST_CASE("C. A flat that winds through every tile is decided at its far end"){
  const auto m = drawn({"999999999999",
                        "955555555559",
                        "999999999959",
                        "955555555559",
                        "959999999999",
                        "955555555533",
                        "999999999999"});
  check_all_cuts(m);
  CHECK(tiled_pits(m, every(1,m.W))[1*m.W+1]==5u*m.W+10);  // its first cell goes to the hollow at its other end
}

TEST_CASE("C. A floor across tiles is one depression, and distant ground drains to it"){
  const auto m = drawn({"~9999999999~",
                        "~8765222678~",
                        "~8765222678~",
                        "~9999999999~"});
  check_all_cuts(m);
  const auto pits = tiled_pits(m, every(1,m.W));
  CHECK(pits[1*m.W+2]==1u*m.W+5);
}

TEST_CASE("C. Negative zero is zero, in every cut"){
  Map m; m.W=6; m.H=3;
  m.z={9,9,9,9,9,9,  -5,-1,0.0f,-0.0f,0.0f,3,  9,9,9,9,9,9};
  m.sea.assign(18,0); m.sea[6]=1;
  check_all_cuts(m);
  for(const auto pit: serial_pits(m)) CHECK(pit==dh::NO_VALUE);   // all of it drains to the sea
}

int main(int argc, char **argv){
  if(argc>1 && argv[1][0]!='-') test_cases_dir=argv[1];
  doctest::Context context(argc, argv);
  return context.run();
}
