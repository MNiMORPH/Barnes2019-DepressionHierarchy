// by_position_test -- the counts of choices left to position (TileDrainage::decided_by_position and ChoiceByPosition) leave
// none out, and mark none that the ground made.
//
// Turned or mirrored, a map has the same ground and another order of positions. So what differs between the
// hierarchy of a map and that of the same map in any of its seven other orientations is what position decided:
//   A. a cell that goes to another depression is marked, or a place that it could go to next goes to another. So all
//      changes start at marked places;
//   B. where nothing is marked, the two hierarchies are the same;
//   C. by hand, one map for each kind of choice, and one for each tie that the ground does settle.
// Built without GDAL.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest.h>

#include "dh_drainage.hpp"

#include <algorithm>
#include <map>
#include <random>
#include <set>
#include <string>
#include <tuple>

namespace rd = richdem;
using Choice = dh::ChoiceByPosition<float>;

struct Map { int W=0, H=0; std::vector<float> z; std::vector<char> sea; };

struct Built {
  std::vector<dh::dh_label_t>    label;
  dh::DepressionHierarchy<float> deps;
  std::vector<Choice>            sills;
  TileDrainage::ByPosition       cells;
};

static Built build(const Map &m){
  Built b;
  rd::Array2D<float> dem(m.W,m.H); rd::Array2D<dh::dh_label_t> label(m.W,m.H,dh::NO_DEP); rd::Array2D<rd::flowdir_t> fd(m.W,m.H,rd::NO_FLOW);
  for(unsigned i=0;i<dem.size();i++){ dem(i)=m.z[i]; if(m.sea[i]) label(i)=dh::OCEAN; }
  std::vector<dh::Outlet<float>> outlets;
  dh::FloodAndAssignDepressions<float,rd::Topology::D8>(dem, label, fd, b.deps, outlets);
  dh::ConstructHierarchy(b.deps, outlets, &b.sills);
  for(int i=0;i<m.W*m.H;i++) b.label.push_back(label(i));
  b.cells = DrainTiles({0,m.W}, m.W, m.H, [&](int x,int y){ return m.z[y*m.W+x]; }, [&](int x,int y){ return m.sea[y*m.W+x]!=0; })[0].decided_by_position();
  return b;
}

// The map in one of its eight orientations: mirrored east to west (1), north to south (2), and its rows and columns
// exchanged (4), in any combination. 3 is a half turn. to[c] is where cell c of the map is in the result.
static Map oriented(const Map &m, const int way, std::vector<int> &to){
  Map t; t.W = way&4 ? m.H : m.W; t.H = way&4 ? m.W : m.H;
  t.z.resize(m.z.size()); t.sea.resize(m.sea.size()); to.resize(m.z.size());
  for(int y=0;y<m.H;y++) for(int x=0;x<m.W;x++){
    int tx = way&4 ? y : x, ty = way&4 ? x : y;
    if(way&1) tx = t.W-1-tx;
    if(way&2) ty = t.H-1-ty;
    to[y*m.W+x] = ty*t.W+tx;
    t.z[ty*t.W+tx] = m.z[y*m.W+x]; t.sea[ty*t.W+tx] = m.sea[y*m.W+x];
  }
  return t;
}
static Map turned(const Map &m){ std::vector<int> to; return oriented(m, 3, to); }

static std::vector<int> around(const Map &m, int c){
  std::vector<int> n; const int x=c%m.W, y=c/m.W;
  for(int j=std::max(0,y-1);j<=std::min(m.H-1,y+1);j++) for(int i=std::max(0,x-1);i<=std::min(m.W-1,x+1);i++) if(i!=x || j!=y) n.push_back(j*m.W+i);
  return n;
}
static float lowest(const Map &m, int c){ float low=m.z[c]; for(const int j: around(m,c)) low=std::min(low,m.z[j]); return low; }

// The hierarchy without its numbers: each depression by its leaves, with its sill, whether it goes to the ocean, and the leaf
// it spills into. `leaf` renames leaves.
static auto shape(const Built &b, const std::vector<dh::dh_label_t> &leaf){
  std::vector<std::set<dh::dh_label_t>> leaves(b.deps.size());
  std::multiset<std::tuple<std::set<dh::dh_label_t>,float,bool,dh::dh_label_t>> s;
  for(std::size_t d=1;d<b.deps.size();d++){
    const auto &dep=b.deps[d];
    if(dep.lchild==dh::NO_VALUE) leaves[d]={leaf.at(d)};
    else { leaves[d]=leaves[dep.lchild]; leaves[d].insert(leaves[dep.rchild].begin(), leaves[dep.rchild].end()); }
    s.insert({leaves[d], dep.out_elev, dep.ocean_parent, leaf.at(dep.geolink)});
  }
  return s;
}

TEST_CASE("A, B. In any of its eight orientations, nothing changes but what is marked"){
  std::mt19937 rng(11), before(11);
  int same=0, merged=0, by_kind[4]={0,0,0,0}, marked_maps=0, changed_maps=0;
  long cells_changed=0;
  for(int k=0;k<8000;k++) for(int way=1;way<8;way++){
    if(way>1) rng=before;                                       // the same map again
    before=rng;
    CAPTURE(k); CAPTURE(way);
    Map m; m.W=2+rng()%14; m.H=2+rng()%14;
    const int levels=2+rng()%(k%2 ? 12 : 300), sea=5+rng()%60, block=1+rng()%3;
    std::vector<float> ground(1000); for(auto &g: ground) g=(float)(1+rng()%levels);
    for(int y=0;y<m.H;y++) for(int x=0;x<m.W;x++){ m.sea.push_back(rng()%sea==0); m.z.push_back(m.sea.back() ? 0 : ground[(y/block)*31+x/block]+(rng()%9==0)); }
    m.sea[0]=1; m.z[0]=0;
    if(std::count(m.sea.begin(),m.sea.end(),1)==(long)m.sea.size()) continue;
    std::vector<int> to;
    const auto a=build(m), b=build(oriented(m, way, to));
    const int n=m.W*m.H;

    REQUIRE(a.deps.empty()==b.deps.empty());
    // The floors are the same, so each leaf of the turned map has the pit of one leaf of the map on its floor
    std::vector<dh::dh_label_t> leaf_a(a.deps.size()), leaf_b(b.deps.size(), 0);
    for(std::size_t d=0;d<a.deps.size();d++) leaf_a[d]=d;
    std::size_t leaves=0;
    for(std::size_t d=1;d<a.deps.size();d++) if(a.deps[d].lchild==dh::NO_VALUE){ leaf_b.at(b.label[to[a.deps[d].pit_cell]])=d; leaves++; }

    const auto changed=[&](int c){ return leaf_b.at(b.label[to[c]])!=a.label[c]; };
    bool any=false;
    for(int c=0;c<n;c++) if(changed(c)){
      any=true; cells_changed++;
      if(a.cells.cell[c]) continue;
      // It goes to the lowest place beside it, or, in a flat, beside the flat. One of these must have changed itself.
      bool next_changed=false;
      std::vector<int> flat{c}; std::set<int> seen{c};
      for(std::size_t i=0;i<flat.size() && !next_changed;i++){
        const float low=lowest(m,flat[i]);
        for(const int j: around(m,flat[i])){
          if(m.z[j]!=low || !seen.insert(j).second) continue;
          if(low==m.z[c] && !m.sea[j] && lowest(m,j)==low) flat.push_back(j);
          else next_changed = next_changed || changed(j);
        }
      }
      CHECK(next_changed);
    }
    const bool marked = !a.sills.empty() || a.cells.slopes_open+a.cells.flats_open>0;
    // The ground leaves the same choices open, seen from either side, as long as all cells go to the same places
    if(!any && a.cells.slopes_open+a.cells.flats_open==0) CHECK(b.cells.slopes_open+b.cells.flats_open==0);
    if(!marked){
      CHECK(shape(a,leaf_a)==shape(b,leaf_b));
      same++; merged += a.deps.size()-1>leaves;
    } else { marked_maps++; changed_maps += any || shape(a,leaf_a)!=shape(b,leaf_b); }
    by_kind[0]+=a.cells.slopes_open>0; by_kind[1]+=a.cells.flats_open>0;
    for(const auto &s: a.sills) by_kind[s.of==Choice::Of::WAY_OUT ? 2 : 3]++;
  }
  MESSAGE("of 8,000 maps in 7 other orientations each: unmarked ",same,", with merged depressions ",merged,"; marked ",marked_maps,", of which the orientation changes ",changed_maps,
          "; cells changed ",cells_changed,"; maps with slopes ",by_kind[0],", flats ",by_kind[1],"; ways out ",by_kind[2],", rings ",by_kind[3]);
  CHECK(same>3000); CHECK(merged>1000); CHECK(cells_changed>10000);
  for(int i=0;i<3;i++) CHECK(by_kind[i]>1000);                  // rings are rare: see C
}

static Map drawn(const std::vector<std::string> &rows){         // digits are elevations, '~' the ocean at 0 m
  Map m; m.W=(int)rows[0].size(); m.H=(int)rows.size();
  for(const auto &r: rows) for(const char ch: r){ m.sea.push_back(ch=='~'); m.z.push_back(ch=='~' ? 0 : (float)(ch-'0')); }
  return m;
}

TEST_CASE("C. A sloping cell between two depressions"){
  // The ridge at 7 has a 3 on each side
  const auto tie=build(drawn({"~9999999","91373199"}));
  CHECK(tie.cells.cell[1*8+3]==TileDrainage::ByPosition::SLOPE);
  CHECK(tie.cells.slopes_open>=1);
  const auto settled=build(drawn({"~9999999","91373299"}));     // the 3s were reached from 1 m and from 2 m
  CHECK(settled.cells.cell[1*8+3]==0);
}

TEST_CASE("C. A flat between two depressions counts once, and all its cells are marked"){
  // The 5s beside the 1s have lower ground. The three between them are the flat.
  const auto tie=build(drawn({"~999999999","9915555519"}));
  CHECK(tie.cells.flats==3);                                    // it, and the two floors
  CHECK(tie.cells.flats_open==1);
  CHECK(std::count(tie.cells.cell.begin(),tie.cells.cell.end(),TileDrainage::ByPosition::FLAT)==3);
  const auto settled=build(drawn({"~999999999","9915555529"}));
  CHECK(settled.cells.flats_open==0);
}

TEST_CASE("C. The way out of a depression, and of a merged one"){
  // The middle basin spills over a 4, to a 2 on either side
  const auto ways=[](const Built &b, dh::flat_c_idx pit){ return std::count_if(b.sills.begin(),b.sills.end(),
    [&](const Choice &s){ return s.of==Choice::Of::WAY_OUT && b.deps[s.dep].lchild==dh::NO_VALUE && b.deps[s.dep].pit_cell==pit; }); };
  CHECK(ways(build(drawn({"~9999999","92414299"})),1*8+3)==1);
  CHECK(ways(build(drawn({"~9999999","93414299"})),1*8+3)==0);
  // Two basins that join over a 3 in the middle
  const auto merged=[](const Built &b){ return std::count_if(b.sills.begin(),b.sills.end(),
    [&](const Choice &s){ return s.of==Choice::Of::WAY_OUT && b.deps[s.dep].lchild!=dh::NO_VALUE; }); };
  CHECK(merged(build(drawn({"~999999999","9251315299"})))==1);
  CHECK(merged(build(drawn({"~999999999","9351315299"})))==0);
}

TEST_CASE("C. Which of a ring of depressions merge first"){
  const auto m=drawn({"~9999","94219","93439","91429","93419","94319","99999"});
  const auto b=build(m);                                        // turned, another tie goes the other way and there is no ring
  CHECK(std::count_if(b.sills.begin(),b.sills.end(),[](const Choice &s){ return s.of==Choice::Of::MERGER; })==1);
}
