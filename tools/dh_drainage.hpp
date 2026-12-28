// dh_drainage -- which leaf depression each cell of a tiled map drains to, without flooding the map.
//
// THE IDEA. In the flood, a cell is labeled by the first of its neighbors to be taken from the queue. Which one that is
// can be read from the ground (dephier/flood_order.hpp):
//   * A cell with a lower neighbor goes to its lowest one; of equals, to the one that the flood takes first.
//   * A FLAT is a connected set of cells of one elevation that have no lower neighbor. The flood takes it whole, from
//     one place. So a flat is decided ONCE: of all the places of its own elevation that touch it, it goes to the one
//     that the flood takes first. If none touches it, it is the floor of a depression, and its pit is its
//     lowest-numbered cell.
// So each cell has one place that it goes to next, and following these ends at a pit or in the ocean.
//
// ACROSS TILES. A tile (columns [x0,x1), all rows) holds its own cells and one column of its neighbors on each side,
// however wide a flat or a depression is. Three things cross the seams: columns beside a seam, the flats that a seam
// cuts, and the places where drainage leaves a tile. The last two are joined in one place (JoinFlats, JoinDrainage),
// from records of the cells beside seams only.
//
// The caller moves the messages: the in-process stitch by function call, the distributed harness between ranks. The
// steps, in order, for every tile:
//     TileDrainage t(...)
//     exchange lowest_at -> take_lowest;    t.find_flats()
//     exchange flats_at (to the left tile); JoinFlats over all t.cut_flats(...) -> t.take_winners
//     t.find_places();
//     exchange places_at -> take_places;    t.choose()
//     number the pits;                      JoinDrainage over all t.ends(first_label) -> t.finish
// DrainTiles, at the end, is that sequence in one process.
//
// It replaces the flat-partition replay (2026-12-27), which flooded each tile again with ever more of its neighbors'
// columns until its labels stopped changing. tiled_drainage_test holds it equal to the serial flood.
#pragma once

#include <dephier/dephier.hpp>

#include <algorithm>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace dh = richdem::dephier;

using FlatPlace = dh::FloodPlace<float>;
constexpr dh::flat_c_idx NO_FLAT = dh::NO_VALUE;

// The flats of one tile that touch a seam. A flat is named by one of its cells, by global number.
struct CutFlats {
  std::vector<dh::flat_c_idx> flat;                               // every flat with a cell beside a seam
  std::vector<FlatPlace>      winner;                             // and the first place that this tile sees touching it
  std::vector<std::pair<dh::flat_c_idx,dh::flat_c_idx>> joined;   // flats that touch across the tile's right seam
};

// Where the drainage of some cells ends within their tile: at a depression or the ocean (then `out` is NO_VALUE), or
// at a cell of another tile.
struct TileEnds {
  std::vector<dh::flat_c_idx> cell;
  std::vector<dh::dh_label_t> label;
  std::vector<dh::flat_c_idx> out;
  std::vector<dh::flat_c_idx> asks;                               // cells of other tiles whose label this one needs
};

class TileDrainage {
 public:
  // elev(x,y) and is_ocean(x,y) take global columns, from x0-1 to x1 where the grid has them
  template<class Elev, class IsOcean>
  TileDrainage(int x0_, int x1_, int W_, int H_, Elev elev, IsOcean is_ocean)
    : x0(x0_), x1(x1_), W(W_), H(H_), h0(std::max(0,x0_-1)), h1(std::min(W_,x1_+1)),
      z(held()), ocean(held()), lowest(held()), place(held()), flat(held(), NO_FLAT), next(held(), dh::NO_VALUE), label(held(), dh::NO_VALUE), direction(held(), 0)
  {
    for(int y=0;y<H;y++) for(int x=h0;x<h1;x++){ z[at(x,y)]=elev(x,y); ocean[at(x,y)]=is_ocean(x,y); }
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++){
      float low = z[at(x,y)];
      if(!ocean[at(x,y)]) neighbors(x,y,[&](int nx,int ny){ low=std::min(low, z[at(nx,ny)]); });
      lowest[at(x,y)] = low;
    }
  }

  // Columns to give to and take from the tile across a seam. x: a global column.
  std::vector<float>          lowest_at(int x) const { return column(lowest,x); }
  std::vector<FlatPlace>      places_at(int x) const { return column(place,x); }
  std::vector<dh::flat_c_idx> flats_at (int x) const { return column(flat,x); }
  void take_lowest(int x, const std::vector<float> &c)    { for(int y=0;y<H;y++) lowest[at(x,y)]=c[y]; }
  void take_places(int x, const std::vector<FlatPlace> &c){ for(int y=0;y<H;y++) place [at(x,y)]=c[y]; }

  // The tile's flats, and for each the first place that touches it
  void find_flats(){
    std::vector<std::size_t> stack;
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++){
      if(!in_flat(at(x,y)) || flat[at(x,y)]!=NO_FLAT) continue;
      const auto  name  = cell(x,y);
      const float level = z[at(x,y)];
      FlatPlace   first = FlatPlace::unreached_pit(name, level);
      flat[at(x,y)] = name;
      stack.assign(1, at(x,y));
      while(!stack.empty()){
        const auto i = stack.back(); stack.pop_back();
        const int cx = h0+static_cast<int>(i%(h1-h0)), cy = static_cast<int>(i/(h1-h0));
        first = std::max(first, FlatPlace::unreached_pit(cell(cx,cy), level));
        neighbors(cx,cy,[&](int nx,int ny){
          const auto j = at(nx,ny);
          if(z[j]!=level) return;
          if(!in_flat(j))                               first = std::max(first, own_place(nx,ny));
          else if(owned(nx) && flat[j]==NO_FLAT)      { flat[j]=name; stack.push_back(j); }
        });
      }
      winner[name] = first;
    }
  }

  // `right`: flats_at of the column across the right seam, or empty if there is none
  CutFlats cut_flats(const std::vector<dh::flat_c_idx> &right) const {
    CutFlats cut;
    std::vector<dh::flat_c_idx> beside;
    if(x0>0) for(int y=0;y<H;y++) beside.push_back(flat[at(x0,  y)]);
    if(x1<W) for(int y=0;y<H;y++) beside.push_back(flat[at(x1-1,y)]);
    std::sort(beside.begin(), beside.end());
    beside.erase(std::unique(beside.begin(), beside.end()), beside.end());
    for(const auto f: beside) if(f!=NO_FLAT){ cut.flat.push_back(f); cut.winner.push_back(winner.at(f)); }
    if(!right.empty())
      for(int y=0;y<H;y++) for(int ny=std::max(0,y-1);ny<=std::min(H-1,y+1);ny++)
        if(flat[at(x1-1,y)]!=NO_FLAT && right[ny]!=NO_FLAT)       // of one elevation, as neither has lower ground beside it
          cut.joined.push_back({flat[at(x1-1,y)], right[ny]});
    return cut;
  }

  // For the flats that cut_flats named, in its order: the first place over all their tiles
  void take_winners(const std::vector<dh::flat_c_idx> &flats, const std::vector<FlatPlace> &first){
    for(std::size_t i=0;i<flats.size();i++) winner[flats[i]] = first[i];
    cut_winners = first;
  }

  // Each own cell's place in the order of the flood: a cell of a flat is taken with its flat
  void find_places(){
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++)
      place[at(x,y)] = in_flat(at(x,y)) ? winner.at(flat[at(x,y)]) : own_place(x,y);
  }

  // Where each cell goes next. Fills pits, in the order of the cells.
  void choose(){
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++){
      const auto i = at(x,y);
      if(ocean[i])          next[i] = cell(x,y);
      else if(in_flat(i)){  next[i] = place[i].cell; if(next[i]==cell(x,y)) pits.push_back(next[i]); }
      else {
        // Cells of one flat are taken together. Between them the ground does not decide, and it makes no difference to the
        // depression: the first by number.
        const FlatPlace *first = nullptr;
        neighbors(x,y,[&](int nx,int ny){                       // in ascending cell number
          const auto j = at(nx,ny);
          if(z[j]!=lowest[i] || (first && !(*first<place[j]))) return;
          first=&place[j]; next[i]=cell(nx,ny); direction[i]=step(nx-x,ny-y);
        });
      }
    }
  }
  std::vector<dh::flat_c_idx> pits;                             // global numbers of the tile's pits

  // Labels the own cells whose drainage ends in this tile, its pits from first_label on. Returns what other tiles can
  // ask for: the cells beside a seam, and the own cells that a cut flat goes to.
  TileEnds ends(const dh::dh_label_t first_label){
    for(std::size_t k=0;k<pits.size();k++) label[at(pits[k])] = first_label+static_cast<dh::dh_label_t>(k);
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++) if(ocean[at(x,y)]) label[at(x,y)] = dh::OCEAN;
    TileEnds e;
    const auto add = [&](const dh::flat_c_idx c){
      const auto end = follow(c);
      e.cell.push_back(c);
      e.label.push_back(owned(end%W) ? label[at(end)] : dh::NO_VALUE);
      e.out  .push_back(owned(end%W) ? dh::NO_VALUE   : end);
    };
    if(x0>0) for(int y=0;y<H;y++) add(cell(x0,  y));
    if(x1<W) for(int y=0;y<H;y++) add(cell(x1-1,y));
    for(const auto &w: cut_winners) if(owned(w.cell%W)) add(w.cell);
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++){
      const auto end = follow(cell(x,y));
      if(!owned(end%W)) e.asks.push_back(end);
    }
    std::sort(e.asks.begin(), e.asks.end());
    e.asks.erase(std::unique(e.asks.begin(), e.asks.end()), e.asks.end());
    return e;
  }

  // `answers`: a label for each of the asks, in their order. Labels every own cell.
  void finish(const std::vector<dh::flat_c_idx> &asks, const std::vector<dh::dh_label_t> &answers){
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++){
      const auto end = follow(cell(x,y));
      label[at(x,y)] = owned(end%W) ? label[at(end)] : answers[std::lower_bound(asks.begin(),asks.end(),end)-asks.begin()];
    }
  }

  // WHERE POSITION DECIDED which depression a cell drains to, because its lowest ways lead to different ones and the
  // ground does not tell them apart. After finish(), and only of a tile that is the whole map: a cut flat's equal places
  // can be in other tiles. A flat is decided once and counts once, however many cells it has.
  struct ByPosition {
    std::size_t slopes=0, slopes_open=0, flats=0, flats_open=0; // cells with lower ground beside them; flats; and those that position decided
    std::vector<char> cell;                                     // per cell of the map: 0, SLOPE, or FLAT
    static constexpr char SLOPE=1, FLAT=2;
  };
  ByPosition decided_by_position() const {
    if(x0!=0 || x1!=W) throw std::runtime_error("decided_by_position: the tile is not the whole map");
    ByPosition p;
    p.cell.assign(z.size(), 0);
    std::unordered_map<dh::flat_c_idx,bool> open;               // by flat
    for(int y=0;y<H;y++) for(int x=0;x<W;x++){
      const auto i = at(x,y);
      if(ocean[i]) continue;
      if(in_flat(i)){
        bool &two = open.try_emplace(flat[i], false).first->second;
        neighbors(x,y,[&](int nx,int ny){
          const auto j = at(nx,ny);
          two = two || (z[j]==z[i] && !in_flat(j) && own_place(nx,ny).ties_with(place[i]) && label[j]!=label[i]);
        });
        continue;
      }
      p.slopes++;
      const FlatPlace *first = nullptr;
      neighbors(x,y,[&](int nx,int ny){ const auto j=at(nx,ny); if(z[j]==lowest[i] && (!first || *first<place[j])) first=&place[j]; });
      bool two = false;
      neighbors(x,y,[&](int nx,int ny){ const auto j=at(nx,ny); two = two || (z[j]==lowest[i] && place[j].ties_with(*first) && label[j]!=label[i]); });
      if(two){ p.slopes_open++; p.cell[i]=ByPosition::SLOPE; }
    }
    p.flats = open.size();
    for(const auto &f: open) p.flats_open += f.second;
    for(std::size_t i=0;i<z.size();i++) if(flat[i]!=NO_FLAT && open.at(flat[i])) p.cell[i]=ByPosition::FLAT;
    return p;
  }

  dh::dh_label_t label_of(int x,int y) const { return label[at(x,y)]; }   // an own cell's leaf depression, or OCEAN
  // The elevation of the first lower ground that an own cell's water comes to, which the order of the sills needs
  // (dephier/sill.hpp): for a cell of a flat, the lowest ground beside the flat, over all its tiles.
  float          onward_of(int x,int y) const { return place[at(x,y)].from; }
  bool           is_flat (int x,int y) const { return in_flat(at(x,y)); }
  // The D8 direction of the neighbor that the cell drains to. NO_FLOW (0) in a flat, which is decided as a whole and not
  // cell by cell, and in the ocean.
  std::int8_t    direction_of(int x,int y) const { return direction[at(x,y)]; }

 private:
  int x0, x1, W, H, h0, h1;                                     // own columns; the grid; columns held
  std::vector<float>          z;
  std::vector<char>           ocean;
  std::vector<float>          lowest;                           // the lowest elevation at the cell or beside it
  std::vector<FlatPlace>      place;
  std::vector<dh::flat_c_idx> flat;                             // own cells only
  std::vector<dh::flat_c_idx> next;                             // own cells only
  std::vector<dh::dh_label_t> label;                            // own cells only
  std::vector<std::int8_t>    direction;                        // own cells only
  std::unordered_map<dh::flat_c_idx,FlatPlace> winner;          // by flat
  std::vector<FlatPlace>      cut_winners;

  std::size_t    held() const { return static_cast<std::size_t>(h1-h0)*H; }
  std::size_t    at(int x,int y) const { return static_cast<std::size_t>(y)*(h1-h0)+(x-h0); }
  std::size_t    at(dh::flat_c_idx c) const { return at(static_cast<int>(c%W), static_cast<int>(c/W)); }
  dh::flat_c_idx cell(int x,int y) const { return static_cast<dh::flat_c_idx>(y)*W+x; }
  bool           owned(int x) const { return x>=x0 && x<x1; }
  bool           in_flat(std::size_t i) const { return !ocean[i] && lowest[i]==z[i]; }
  FlatPlace      own_place(int x,int y) const {
    return ocean[at(x,y)] ? FlatPlace::ocean_cell(cell(x,y), z[at(x,y)]) : FlatPlace::reached(cell(x,y), lowest[at(x,y)]);
  }
  static std::int8_t step(int dx,int dy){
    for(int n=1;n<=8;n++) if(richdem::d8x[n]==dx && richdem::d8y[n]==dy) return static_cast<std::int8_t>(n);
    return richdem::NO_FLOW;
  }
  template<class F> void neighbors(int x,int y,F f) const {
    for(int ny=std::max(0,y-1);ny<=std::min(H-1,y+1);ny++) for(int nx=std::max(h0,x-1);nx<=std::min(h1-1,x+1);nx++)
      if(nx!=x || ny!=y) f(nx,ny);
  }
  template<class T> std::vector<T> column(const std::vector<T> &v,int x) const {
    std::vector<T> c; c.reserve(H); for(int y=0;y<H;y++) c.push_back(v[at(x,y)]); return c;
  }
  // The last cell on the way from own cell c, within the tile or just out of it. Shortens the way as it goes.
  dh::flat_c_idx follow(dh::flat_c_idx c){
    dh::flat_c_idx end = c;
    while(owned(end%W) && next[at(end)]!=end) end = next[at(end)];
    while(c!=end){ const auto n = next[at(c)]; next[at(c)] = end; c = n; if(!owned(c%W)) break; }
    return end;
  }
};

// Over all tiles: the flats that touch across seams are one flat, and it goes to the first of their winners. Replaces
// each tile's winners by those of the whole flats.
inline void JoinFlats(std::vector<CutFlats> &tiles){
  std::unordered_map<dh::flat_c_idx,dh::flat_c_idx> parent;
  std::unordered_map<dh::flat_c_idx,FlatPlace>      first;
  const auto root = [&](dh::flat_c_idx f){ while(parent.at(f)!=f) f = parent[f] = parent[parent[f]]; return f; };
  for(const auto &t: tiles) for(const auto f: t.flat) parent[f] = f;
  for(const auto &t: tiles) for(const auto &j: t.joined) parent[root(j.first)] = root(j.second);
  for(const auto &t: tiles) for(std::size_t i=0;i<t.flat.size();i++){
    const auto [known, is_new] = first.try_emplace(root(t.flat[i]), t.winner[i]);
    if(!is_new) known->second = std::max(known->second, t.winner[i]);
  }
  for(auto &t: tiles) for(std::size_t i=0;i<t.flat.size();i++) t.winner[i] = first.at(root(t.flat[i]));
}

// Over all tiles: follows drainage from tile to tile. Returns a label for each of each tile's asks, in their order.
inline std::vector<std::vector<dh::dh_label_t>> JoinDrainage(const std::vector<TileEnds> &tiles){
  struct End { dh::dh_label_t label; dh::flat_c_idx out; };
  std::unordered_map<dh::flat_c_idx,End> ends;
  for(const auto &t: tiles) for(std::size_t i=0;i<t.cell.size();i++) ends[t.cell[i]] = {t.label[i], t.out[i]};
  std::vector<std::vector<dh::dh_label_t>> answers(tiles.size());
  std::vector<dh::flat_c_idx> way;
  for(std::size_t k=0;k<tiles.size();k++) for(auto c: tiles[k].asks){
    way.clear();
    while(ends.at(c).out!=dh::NO_VALUE){ way.push_back(c); c = ends.at(c).out; }
    const auto label = ends.at(c).label;
    for(const auto w: way) ends[w] = {label, dh::NO_VALUE};
    answers[k].push_back(label);
  }
  return answers;
}

// The whole sequence in one process, for tiles [bounds[t],bounds[t+1]).
// Pits are numbered from 1, tile by tile, in the order of each tile's cells.
template<class Elev, class IsOcean>
std::vector<TileDrainage> DrainTiles(const std::vector<int> &bounds, int W, int H, Elev elev, IsOcean is_ocean){
  const std::size_t n = bounds.size()-1;
  std::vector<TileDrainage> t;
  for(std::size_t k=0;k<n;k++) t.emplace_back(bounds[k], bounds[k+1], W, H, elev, is_ocean);
  for(std::size_t k=0;k+1<n;k++){
    const int right=bounds[k+1], left=right-1;
    t[k].take_lowest(right, t[k+1].lowest_at(right)); t[k+1].take_lowest(left, t[k].lowest_at(left));
  }
  for(auto &tile: t) tile.find_flats();
  std::vector<CutFlats> cut;
  for(std::size_t k=0;k<n;k++) cut.push_back(t[k].cut_flats(k+1<n ? t[k+1].flats_at(bounds[k+1]) : std::vector<dh::flat_c_idx>{}));
  JoinFlats(cut);
  for(std::size_t k=0;k<n;k++){ t[k].take_winners(cut[k].flat, cut[k].winner); t[k].find_places(); }
  for(std::size_t k=0;k+1<n;k++){
    const int right=bounds[k+1], left=right-1;
    t[k].take_places(right, t[k+1].places_at(right)); t[k+1].take_places(left, t[k].places_at(left));
  }
  std::vector<TileEnds> ends;
  dh::dh_label_t next_label = 1;
  for(auto &tile: t){ tile.choose(); ends.push_back(tile.ends(next_label)); next_label += tile.pits.size(); }
  const auto answers = JoinDrainage(ends);
  for(std::size_t k=0;k<n;k++) t[k].finish(ends[k].asks, answers[k]);
  return t;
}
