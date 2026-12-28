// rules_check_dump -- reads small maps from stdin and prints what the library makes of them, for tools/rules_check.py,
// which holds it to the rules. No logic of its own. Built without GDAL.
// Input, repeated:  mode W H ; W*H elevations ; W*H masks (0 no cell, 1 land, 2 ocean) ; [mode n only] W*H exit kinds ; W*H exit levels
// mode r: the raster flood (mask 0 is not allowed).  mode n: the network of the listed cells.
#include <dephier/network_of_cells.hpp>
#include "dh_drainage.hpp"
#include <cstdio>
#include <iostream>
#include <vector>
namespace rd = richdem; namespace dh = richdem::dephier;
template<class D> static void deps_out(const std::vector<D> &deps, bool area){
  std::printf("D %zu\n", deps.size());
  for(const auto &d: deps){
    std::printf("%u %.9g %u %.9g %u %u %u %u %u %d %u %.17g", d.pit_cell, (double)d.pit_elev, d.out_cell, (double)d.out_elev, d.parent, d.odep, d.geolink, d.lchild, d.rchild, (int)d.ocean_parent, d.cell_count, d.dep_vol);
    std::printf(" %zu", d.ocean_linked.size()); for(auto o: d.ocean_linked) std::printf(" %u", o);
    std::printf("\n");
  }
}
int main(){
  char mode; int W,H;
  while(std::cin>>mode>>W>>H){
    const int n=W*H; std::vector<float> z(n); std::vector<int> mask(n), ek(n,0); std::vector<float> el(n,0);
    for(auto &v: z) std::cin>>v;
    for(auto &v: mask) std::cin>>v;
    if(mode=='n'){ for(auto &v: ek) std::cin>>v; for(auto &v: el) std::cin>>v; }
    try{
      if(mode=='r'){
        rd::Array2D<float> dem(W,H); rd::Array2D<dh::dh_label_t> label(W,H,dh::NO_DEP); rd::Array2D<rd::flowdir_t> fd(W,H,rd::NO_FLOW);
        for(int i=0;i<n;i++){ dem(i)=z[i]; if(mask[i]==2) label(i)=dh::OCEAN; }
        std::vector<dh::ChoiceByPosition<float>> by;
        auto deps = dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem,label,fd,&by);
        std::printf("OK\nL"); for(int i=0;i<n;i++) std::printf(" %u", label(i));
        std::printf("\nR"); for(int i=0;i<n;i++) std::printf(" %d", fd(i)==rd::NO_FLOW ? -1 : i+rd::d8x[fd(i)]+rd::d8y[fd(i)]*W);
        std::printf("\n"); deps_out(deps,false);
        { const auto p = DrainTiles({0,W}, W, H, [&](int x,int y){ return z[y*W+x]; }, [&](int x,int y){ return mask[y*W+x]==2; })[0].decided_by_position();
          std::printf("P %zu %zu %zu %zu", p.slopes, p.slopes_open, p.flats, p.flats_open); for(const auto c: p.cell) std::printf(" %d", (int)c); std::printf("\n"); }
        { const auto o = dh::CellsInFillingOrder(dem, label, deps);
          std::printf("O %zu", o.cell.size()); for(const auto c: o.cell) std::printf(" %u", c); for(const auto v: o.first) std::printf(" %zu", v); for(const auto v: o.new_level) std::printf(" %d", (int)v); std::printf("\n"); }
        std::printf("B %zu\n", by.size());
        for(const auto &b: by) std::printf("%d %u %u %u %u %u\n", (int)b.of, b.dep, b.taken.sill.out_cell, b.taken.to, b.other.sill.out_cell, b.other.to);
      } else {
        dh::ListedCells cells; cells.ocean_kind=9; std::vector<int> place(n,-1);
        for(int i=0;i<n;i++) if(mask[i]){ place[i]=(int)cells.x.size(); cells.x.push_back(i%W); cells.y.push_back(i/W); cells.elevation.push_back(z[i]); cells.area.push_back(1.0+(i%3)); cells.ocean.push_back(mask[i]==2); }
        const auto net = dh::NetworkOfCells(cells, [&](int x,int y,float ground){
          if(x<0||y<0||x>=W||y>=H) return dh::Exit{};
          const int i=y*W+x;
          if(ek[i]==1) return dh::Exit{1, el[i]};
          if(ek[i]==2) return dh::Exit{2, ground};
          return dh::Exit{}; });
        const auto h = dh::GetNetworkDepressionHierarchy(net);
        std::printf("OK\nL"); for(int i=0;i<n;i++) if(place[i]>=0) std::printf(" %u", h.label[place[i]]);
        std::printf("\nR"); for(int i=0;i<n;i++) if(place[i]>=0){ const auto r=h.receiver[place[i]]; std::printf(" %d", r==dh::NO_RECEIVER ? -1 : r==dh::DRAINS_OUT ? -2 : (int)r); }
        std::printf("\n"); deps_out(h.deps,true);
        std::printf("A"); for(const auto &d: h.deps) std::printf(" %.17g", d.dep_area);
        std::printf("\nX"); for(std::size_t c=0;c<net.cells();c++) std::printf(" %d:%.9g", (int)net.exit_kind[c], (double)net.exit_level[c]);
        std::printf("\nK"); for(int i=0;i<n;i++) if(place[i]>=0) std::printf(" %d", (int)h.cell_leaves_by[place[i]]);
        std::printf("\nS"); for(const auto k: h.spill_leaves_by) std::printf(" %d", (int)k);
        { const auto o = dh::CellsInFillingOrder(net, h);
          std::printf("\nO %zu", o.cell.size()); for(const auto c: o.cell) std::printf(" %u", c); for(const auto v: o.first) std::printf(" %zu", v); for(const auto v: o.new_level) std::printf(" %d", (int)v); }
        std::printf("\nB 0\n");
      }
    } catch(const std::exception &e){ std::printf("ERR %s\n", e.what()); }
    std::fflush(stdout);
  }
}
