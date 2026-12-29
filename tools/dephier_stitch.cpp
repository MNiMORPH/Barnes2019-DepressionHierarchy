// dephier_stitch -- in-process tiled DepressionHierarchy build, diffed against serial.
//
//   drain:     every cell's leaf depression, tile by tile, with only columns beside the seams crossing them
//              (dh_drainage.hpp). No tile is flooded, and nothing has to be put right at the seams afterwards.
//   outlets:   the outlet set, from the labels: adjacencies within each tile, then Barnes' HandleEdge across the seams.
//   assemble:  one global ConstructHierarchyAndVolumes.
//   verify:    canonical signature, labels, and flow directions must equal the serial build's.
//
// Each tile works from its own cells and one column on each side, so the per-rank footprint of the distributed build
// (dephier_mpi.cpp, which runs the same steps) is O(N/P) + O(boundary). The one part that is centralized is the final
// ConstructHierarchyAndVolumes (grid-free, O(#depressions)).

#include "dh_canonical.hpp"
#include "dh_check.hpp"      // CheckLabels, CheckFlowdirs  (shared with tools/dephier_mpi.cpp)
#include "dh_drainage.hpp"   // DrainTiles                  (shared with tools/dephier_mpi.cpp)
#include "dh_flats.hpp"      // ResolveFlatFlowdirs[_*]   (shared with tools/dephier_mpi.cpp)
#include "dh_outlets.hpp"    // OutletDB / outlet_scan_*    (shared with tools/dephier_mpi.cpp, ENH-5)
#include "dh_read.hpp"       // ReadNorthUp

#include <dephier/dephier.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/flowmet/d8_flowdirs.hpp>
#include <richdem/flats/flats.hpp>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace rd = richdem;
namespace dh = richdem::dephier;

using dh::dh_label_t;
using dh::OCEAN;
using dh::NO_DEP;

static rd::Array2D<dh_label_t> ocean_labels(const rd::Array2D<float> &dem, float ocean_level){
  rd::Array2D<dh_label_t> label(dem.width(), dem.height(), NO_DEP);
  for(unsigned int i=0;i<dem.size();i++)
    if(dem.is_no_data(i) || dem(i)==ocean_level)
      label(i) = OCEAN;
  return label;
}

// Whole-grid stitch state: the environment (shared, immutable) plus the built objects threaded
// through the build stages below. This mirrors dephier_mpi's RankCtx -- there each rank carries one
// tile's slice; here a single process holds the whole grid, so the "state" is the global tree plus
// the label/flowdir grids. The build stages read/write these members; main runs them in order and
// then reads the results (via reference-aliases) for the verification section.
struct StitchState {
  const rd::Array2D<float>& full;               // environment (immutable through the build)
  const std::vector<int>&   bounds;
  int   ntiles, W, H;
  float ocean_level;
  dh::DepressionHierarchy<float> G;             // assembled global hierarchy (built state, from here on)
  rd::Array2D<dh_label_t>        gLabel;        // global label grid
  rd::Array2D<int8_t>            gFix;          // per-cell flowdirs
  rd::Array2D<float>             onward;        // per cell, the first lower ground that its water comes to
  std::vector<dh::Outlet<float>> outlets;       // re-derived outlet set fed to ConstructHierarchyAndVolumes

  StitchState(const rd::Array2D<float>& full_, const std::vector<int>& bounds_, float ocean_level_)
    : full(full_), bounds(bounds_), ntiles((int)bounds_.size()-1), W(full_.width()), H(full_.height()),
      ocean_level(ocean_level_) {}

  int tile_of(int x) const { int t=0; while(t+1<(int)bounds.size() && x>=bounds[t+1]) t++; return t; }
  bool is_ocean(int x,int y) const { return full.is_no_data(x,y) || full(x,y)==ocean_level; }
};

// Stage 1: drain the tiles. Fills the leaves of G, one for each pit, and gLabel; and gFix with the direction of every cell
// that has a lower neighbour. Flats follow in fix_flowdirs.
static void drain_tiles(StitchState &st){
  const auto& full=st.full; const auto& bounds=st.bounds; auto& G=st.G;
  const auto tiles = DrainTiles(bounds, st.W, st.H, [&](int x,int y){ return full(x,y); }, [&](int x,int y){ return st.is_ocean(x,y); });
  G.emplace_back();                                          // the ocean, as in FloodAndAssignDepressions
  G[0].pit_elev = -std::numeric_limits<float>::infinity();
  G[0].dep_label = OCEAN;
  st.gLabel = rd::Array2D<dh_label_t>(st.W, st.H, OCEAN);
  st.gFix   = rd::Array2D<int8_t>(st.W, st.H, rd::NO_FLOW);
  st.onward = rd::Array2D<float>(st.W, st.H);
  for(int t=0;t<st.ntiles;t++){
    for(const auto pit : tiles[t].pits){
      auto &d = G.emplace_back();
      d.pit_cell = pit; d.pit_elev = full(pit); d.dep_label = G.size()-1;
    }
    for(int y=0;y<st.H;y++) for(int x=bounds[t];x<bounds[t+1];x++){
      st.gLabel(x,y) = tiles[t].label_of(x,y);
      st.gFix(x,y)   = tiles[t].direction_of(x,y);
      st.onward(x,y) = tiles[t].onward_of(x,y);
    }
  }
}

// Stage 2: flow directions on flats: Barnes-2014 resolve_flats, tile by tile with one column exchanged at each seam. This is
// about the way that water runs across a flat, not about which depression the flat belongs to.
static void fix_flowdirs(StitchState &st){ ResolveFlatFlowdirsRelaxedTiled(st.full, st.bounds, st.gFix); }

// Stage 3: the global outlet set (Barnes' join) from the label grid, via the shared scan (dh_outlets.hpp, ENH-5): intra-tile
// D8 adjacencies, then Barnes' HandleEdge across each internal seam. Both feed one database keyed on the depression pair,
// keeping the lowest sill -- the rule of the serial flood (dephier/sill.hpp). OutletSkip drops a cell only if
// NoData-and-not-OCEAN. Fills st.outlets. DH_AUDIT_VS_SERIAL compares them with the serial flood's own.
static void build_outlets(StitchState &st){
  const auto& full=st.full; const auto& bounds=st.bounds; auto& gLabel=st.gLabel; auto& outlets=st.outlets;
  const auto tile_of=[&](int x){ return st.tile_of(x); };
    const int W = full.width(), H = full.height();
    OutletDB<dh::flat_c_idx> odb;
    const auto label  = [&](int x,int y){ return gLabel(x,y); };
    const auto elev   = [&](int x,int y){ return full(x,y); };
    const auto cidx   = [&](int x,int y){ return full.xy_to_i(x,y); };
    const auto nodata = [&](int x,int y){ return full.is_no_data(x,y); };
    const auto onward = [&](int x,int y){ return st.onward(x,y); };
    OutletScanIntra(odb, 0, W, W, H, label, elev, cidx, nodata, onward,
                      [&](int x,int nx){ return tile_of(x)==tile_of(nx); });
    for(size_t b=1;b+1<bounds.size();b++){
      const int cA=bounds[b]-1, cB=bounds[b];     // the two columns straddling the seam
      OutletScanSeam(odb, H,
        [&](int y){return gLabel(cA,y);},[&](int y){return full(cA,y);},[&](int y){return full.xy_to_i(cA,y);},[&](int y){return full.is_no_data(cA,y);},[&](int y){return onward(cA,y);},
        [&](int y){return gLabel(cB,y);},[&](int y){return full(cB,y);},[&](int y){return full.xy_to_i(cB,y);},[&](int y){return full.is_no_data(cB,y);},[&](int y){return onward(cB,y);});
    }

    for(const auto &kv : odb.db)
      outlets.emplace_back(kv.first.first, kv.first.second, kv.second);
}

static void print_usage(const char *prog){
  std::cout <<
    "Usage: "<<prog<<" <Input DEM> <Ocean Level> <Split Cols>\n"
    "\n"
    "In-process tiled DepressionHierarchy 'stitch': builds the hierarchy from column\n"
    "tiles and diffs it against a full-grid serial build (validation harness).\n"
    "\n"
    "Positional arguments:\n"
    "  <Input DEM>      Raster readable by GDAL.\n"
    "  <Ocean Level>    Elevation at/below which a cell (or any NoData cell) is ocean\n"
    "                   / base level.\n"
    "  <Split Cols>     Comma-separated interior column indices to cut into tiles\n"
    "                   (e.g. \"2,4,6\" -> 4 tiles).\n"
    "\n"
    "Modes (environment variables; set to any value to enable):\n"
    "  DH_AUDIT_VS_SERIAL        Diff the tiled outlet set against a fresh serial\n"
    "                            flood's outlets (tie-break diagnostics).\n";
}

int main(int argc, char **argv){
  if(argc>=2){ const std::string a1=argv[1]; if(a1=="-h" || a1=="--help"){ print_usage(argv[0]); return 0; } }
  if(argc!=4){
    print_usage(argv[0]);
    return -1;
  }
  const std::string in_name     = argv[1];
  const float       ocean_level = std::stod(argv[2]);

  rd::Array2D<float> full = ReadNorthUp(in_name);

  std::vector<int> bounds = {0};
  {
    std::string s = argv[3];
    size_t p = 0;
    while(true){
      size_t q = s.find(',', p);
      bounds.push_back(std::stoi(s.substr(p, q-p)));
      if(q==std::string::npos) break;
      p = q+1;
    }
  }
  bounds.push_back(full.width());

  StitchState st(full, bounds, ocean_level);

  // ---- build pipeline: run the stages in order; each reads/writes st (see the stage functions above) ----
  drain_tiles(st);                             // every cell's leaf depression -> G (leaves), gLabel, gFix
  fix_flowdirs(st);                            // flow directions on flats -> gFix
  build_outlets(st);                           // the outlet set, from the labels -> outlets

  // Handles for the audits + verification below (the build objects now live on st).
  auto& G       = st.G;
  auto& gLabel  = st.gLabel;
  auto& gFix    = st.gFix;
  auto& outlets = st.outlets;

  // ---- DEBUG: compare the tiled outlet set fed to ConstructHierarchyAndVolumes against SERIAL's own outlets ----
  // Set DH_AUDIT_VS_SERIAL=1. ConstructHierarchy's outlet sort (dephier.hpp:660) is fully deterministic on the outlet
  // SET (out_elev -> beyond_elev -> out_cell -> onto_cell), so if the tiled build feeds the SAME outlets serial
  // does, it reproduces serial's tree exactly. This audits that: a fresh serial FloodAndAssignDepressions's outlets vs the
  // tiled `outlets`, keyed namespace-free by the endpoint depressions' pit cells. A differing out_cell on a
  // shared pair (same out_elev) is a TIE the tiled outlet re-derivation broke differently than serial's
  // flood -- the source of the meta-ordering / meta-vs-ocean_linked residual, and an OUR-SIDE fix (no serial
  // change) iff serial's own choice is itself deterministic/reproducible.
  if(std::getenv("DH_AUDIT_VS_SERIAL")){
    rd::Array2D<dh_label_t> a_label = ocean_labels(full, ocean_level);
    rd::Array2D<int8_t> a_fd(full.width(), full.height(), rd::NO_FLOW);
    dh::DepressionHierarchy<float> a_deps; std::vector<dh::Outlet<float>> a_out;
    dh::FloodAndAssignDepressions<float,rd::Topology::D8>(full, a_label, a_fd, a_deps, a_out, true);
    const auto keyOf=[&](const dh::DepressionHierarchy<float>&D, dh_label_t a, dh_label_t b){
      const auto pc=[&](dh_label_t x)->long{ return (x==OCEAN||x>=D.size()||D[x].pit_cell==dh::NO_VALUE)?-1:(long)D[x].pit_cell; };
      const long pa=pc(a), pb=pc(b); return std::make_pair(pa, pb); };
    std::map<std::pair<long,long>,std::pair<float,long>> smap, tmap;
    for(auto&o:a_out)   smap[keyOf(a_deps,o.from,o.to)]={o.sill.out_elev,(long)o.sill.out_cell};
    for(auto&o:outlets) tmap[keyOf(G,     o.from,o.to)]={o.sill.out_elev,(long)o.sill.out_cell};
    long same=0, cdiff=0, ediff=0, only_s=0, only_t=0;
    for(auto&kv:smap){ auto it=tmap.find(kv.first);
      if(it==tmap.end()){ only_s++; continue; }
      if(kv.second.first!=it->second.first) ediff++;
      else if(kv.second.second!=it->second.second){ cdiff++;
        std::cerr<<"  OUTLET out_cell diff at pit-pair ("<<kv.first.first<<","<<kv.first.second<<") elev="
                 <<kv.second.first<<": serial out_cell="<<kv.second.second<<" tiled="<<it->second.second<<"\n"; }
      else same++; }
    for(auto&kv:tmap) if(smap.find(kv.first)==smap.end()) only_t++;
    std::cerr<<"AUDIT-VS-SERIAL "<<in_name<<" splits="<<argv[3]<<": serial_outlets="<<a_out.size()
             <<" tiled_outlets="<<outlets.size()<<" same="<<same<<" out_cell_diff="<<cdiff
             <<" out_elev_diff="<<ediff<<" only_serial="<<only_s<<" only_tiled="<<only_t<<"\n";
  }

  dh::ConstructHierarchyAndVolumes<float>(G, outlets, full, gLabel);

  // ---- serial ground truth ----
  SerialBuild serial{ocean_labels(full, ocean_level), rd::Array2D<int8_t>(full.width(), full.height(), rd::NO_FLOW), {}};
  serial.deps = dh::GetDepressionHierarchy<float,rd::Topology::D8>(full, serial.label, serial.fd);
  const auto &S = serial.deps; const auto &s_label = serial.label;

  const std::string about = in_name+" splits="+argv[3];
  const bool labels_ok  = CheckLabels  ("STITCH-LABEL", about, serial, G, gLabel);
  const bool flowdir_ok = CheckFlowdirs("FLOWDIR", about, full, serial, [&](int x,int y){ return st.is_ocean(x,y); }, gFix);

  // ---- compare ----
  const std::string sig_stitch = dhtest::canonicalize(G);
  const std::string sig_serial = dhtest::canonicalize(S);
  const auto iv_stitch = dhtest::invariants(G);
  const auto iv_serial = dhtest::invariants(S);

  std::cerr<<"serial nodes="<<iv_serial.n_nodes<<" (leaf "<<iv_serial.n_leaf<<", meta "<<iv_serial.n_meta<<")"
           <<"  stitch nodes="<<iv_stitch.n_nodes<<" (leaf "<<iv_stitch.n_leaf<<", meta "<<iv_stitch.n_meta<<")\n";
  std::cerr<<"serial total_dep_vol="<<iv_serial.total_dep_vol<<"  stitch total_dep_vol="<<iv_stitch.total_dep_vol<<"\n";

  const bool ok = (sig_stitch==sig_serial);
  std::cout<<(ok ? "STITCH-MATCH " : "STITCH-DIFFER ")<<in_name<<" splits="<<argv[3]<<"\n";

  // The node count, for a tree that differs from serial's: with as many depressions, only their order in the tree differs.
  const bool decomp_ok = (iv_stitch.n_nodes == iv_serial.n_nodes);
  std::cout<<(decomp_ok ? "STITCH-DECOMP-CORRECT " : "STITCH-DECOMP-INCORRECT ")<<in_name
           <<" splits="<<argv[3]<<" nodes(serial="<<iv_serial.n_nodes<<" stitch="<<iv_stitch.n_nodes<<")\n";

  // The total depression volume. The tolerance is for the order of summation. An open depression makes it infinite.
  const double v_s = iv_serial.total_dep_vol, v_d = iv_stitch.total_dep_vol;
  const bool vol_ok = std::isfinite(v_s) && std::isfinite(v_d) &&
                      std::fabs(v_d - v_s) <= 1e-6 * std::max(1.0, std::fabs(v_s));
  std::cout<<(vol_ok ? "STITCH-VOL-MATCH " : "STITCH-VOL-DIFFER ")<<in_name
           <<" splits="<<argv[3]<<" total_dep_vol(serial="<<v_s<<" stitch="<<v_d<<")\n";

  // Leaf-set verdict: exactly serial's multiset of leaves -- same (pit_elev, out_elev, cell_count, dep_vol) -- whatever the
  // meta tree above them. If the leaf sets MATCH and the tree DIFFERs, only its shape is in question.
  {
    const auto leafset=[&](const dh::DepressionHierarchy<float>&D){
      std::vector<std::string> v;
      for(dh_label_t i=1;i<D.size();i++){ const auto&d=D[i];
        if(d.lchild==dh::NO_VALUE && d.rchild==dh::NO_VALUE)
          v.push_back(dhtest::quant(d.pit_elev,4)+","+dhtest::quant(d.out_elev,4)+","
                      +std::to_string(d.cell_count)+","+dhtest::quant(d.dep_vol,4)); }
      std::sort(v.begin(),v.end()); return v; };
    const auto ls=leafset(S), lg=leafset(G);
    std::cout<<((ls==lg)?"STITCH-LEAFSET-MATCH ":"STITCH-LEAFSET-DIFFER ")<<in_name
             <<" splits="<<argv[3]<<" leaves(serial="<<ls.size()<<" stitch="<<lg.size()<<")\n";
  }

  // Split-invariance signature: a hash of the tiled build's canonical tree. Two runs at different splits must print the same
  // one, which can be checked where there is no serial build to compare with.
  std::cout<<"STITCH-SIG "<<in_name<<" splits="<<argv[3]<<" sig="<<std::hash<std::string>{}(sig_stitch)<<"\n";

  if(!ok){
    // Localize the divergence. `pit_of` identifies the depression a cell belongs to
    // by that depression's pit cell (label-namespace-independent). raw (walk=false):
    // serial's wavefront leaf vs the resolved gLabel that feeds outlet discovery.
    // leaf (walk=true): the depression each cell ultimately resolves into.
    const auto pit_of = [&](const dh::DepressionHierarchy<float> &deps,
                            const rd::Array2D<dh_label_t> &lab, int x, int y, bool walk)->int{
      dh_label_t c = lab(x,y);
      if(walk){ const float e=full(x,y);
        for(std::size_t g=0; c!=OCEAN && c<deps.size() && e>deps[c].out_elev && g<=deps.size(); g++)
          c=deps[c].parent; }
      if(c==OCEAN || c>=deps.size()) return -1;
      if(walk && deps[c].lchild!=dh::NO_VALUE) return -2;   // meta: pit cell is order-dependent
      return (int)deps[c].pit_cell;
    };
    int rawdiff=0, leafdiff=0;
    for(int y=0;y<full.height();y++) for(int x=0;x<full.width();x++){
      if(full.is_no_data(x,y)) continue;
      if(pit_of(S,s_label,x,y,false)!=pit_of(G,gLabel,x,y,false)) rawdiff++;
      if(pit_of(S,s_label,x,y,true )!=pit_of(G,gLabel,x,y,true )) leafdiff++;
    }
    std::cerr<<"  raw-label diffs="<<rawdiff<<"  leaf-assignment diffs="<<leafdiff<<"\n";

    // For each cell whose resolved leaf differs, dump the depression chain in both
    // builds (label-namespace-independent: identify a node by its pit cell's x,y).
    const auto pxy = [&](const dh::DepressionHierarchy<float> &deps, dh_label_t c)->std::string{
      if(c==dh::NO_VALUE) return "-";
      if(c==OCEAN) return "OCEAN";
      if(c>=deps.size()) return "stale";               
      if(deps[c].pit_cell==dh::NO_VALUE) return "meta(no-pit)";
      const int px=deps[c].pit_cell%full.width(), py=deps[c].pit_cell/full.width(); std::ostringstream os;
      os<<"pit("<<px<<","<<py<<")"; return os.str();
    };
    const auto dump_chain = [&](const char *tag, const dh::DepressionHierarchy<float> &deps,
                                const rd::Array2D<dh_label_t> &lab, int x, int y){
      std::cerr<<"    "<<tag<<" cell("<<x<<","<<y<<") elev="<<full(x,y)<<":\n";
      dh_label_t c = lab(x,y);
      for(int depth=0; c!=OCEAN && c<deps.size() && depth<12; depth++){
        const auto &d = deps[c];
        std::cerr<<"      "<<pxy(deps,c)<<" pit_elev="<<d.pit_elev<<" out_elev="<<d.out_elev
                 <<" lchild="<<pxy(deps,d.lchild)<<" rchild="<<pxy(deps,d.rchild)
                 <<" #ocean_linked="<<d.ocean_linked.size()<<"\n";
        c = d.parent;
      }
    };
    int shown=0;
    for(int y=0;y<full.height() && shown<3;y++) for(int x=0;x<full.width() && shown<3;x++){
      if(full.is_no_data(x,y)) continue;
      if(pit_of(S,s_label,x,y,true)!=pit_of(G,gLabel,x,y,true)){
        std::cerr<<"  --- leaf-diff cell #"<<shown<<" ---\n";
        dump_chain("SERIAL", S, s_label, x, y);
        dump_chain("STITCH", G, gLabel, x, y);
        // Full field set of the stitch node the cell lands in, and who references it.
        const dh_label_t c = gLabel(x,y);
        if(c<G.size()){
          const auto &d = G[c];
          std::cerr<<"    STITCH node "<<c<<" "<<pxy(G,c)<<": parent="<<pxy(G,d.parent)
                   <<" odep="<<pxy(G,d.odep)<<" geolink="<<pxy(G,d.geolink)
                   <<" ocean_parent="<<d.ocean_parent<<" cc="<<d.cell_count<<" dv="<<d.dep_vol<<" ol={";
          for(auto o: d.ocean_linked) std::cerr<<pxy(G,o)<<" ";
          std::cerr<<"}\n";
        } else std::cerr<<"    STITCH node "<<c<<"\n";
        shown++;
      }
    }

    std::cerr<<"  serial: "<<sig_serial.substr(0,300)<<"\n";
    std::cerr<<"  stitch: "<<sig_stitch.substr(0,300)<<"\n";
  }
  return (ok && labels_ok && flowdir_ok) ? 0 : 1;   // bit-identity = tree (canonical), labels, AND per-cell flowdirs
}
