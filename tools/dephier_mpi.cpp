// dephier_mpi -- distributed DepressionHierarchy on the thread-comm shim (comm_thread.hpp),
// the no-cluster validation transport that ports to real MPI unchanged. 
//
// Design principle (Wickert): keep everything LOCAL as much as possible -- each rank owns one
// tile, runs on its own columns, and only 1-cell perimeter strips cross a seam. Nothing gathers
// a per-cell field to rank 0; only the O(boundary) linkage and (later) the meta-tree do. This
// mirrors richdem's parallel_priority_flood, which writes each filled tile to disk itself and
// ships only its edge/graph up (main.cpp:328 saveGDAL vs :654 CommSend(job1)).
//
// Each rank holds its own columns and one more on each side. It gives every own cell to a leaf depression without flooding
// (dh_drainage.hpp), finds the outlets between them (dh_outlets.hpp), and sends both to rank 0, which assembles the tree.
// The in-process stitch (dephier_stitch.cpp) runs the same steps by function calls.
//
// VERIFIED against the serial flood on the full grid, in this program: labels, tree, volumes, flow directions.

// Comm backend: the thread shim (in-process validation) by default, or real MPI when built with
// -DDH_USE_MPI (one rank per process; launch with `mpirun -np <ntiles>`). Both expose the same
// commt API, so the algorithm code below is identical -- only the transport and driver differ.
#ifdef DH_USE_MPI
#include "tools/comm_mpi.hpp"
#else
#include "tools/comm_thread.hpp"
#endif
#include "dh_canonical.hpp"   // dhtest::canonicalize / invariants (shared with the stitch)
#include "dh_check.hpp"       // CheckLabels, CheckFlowdirs       (shared with the stitch)
#include "dh_drainage.hpp"    // TileDrainage, JoinFlats/Drainage (shared with the stitch)
#include "dh_flats.hpp"       // ResolveFlatFlowdirs[_*]        (shared with the stitch)
#include "dh_outlets.hpp"     // OutletDB / outlet_scan_*         (shared with the stitch, ENH-5)
#include "dh_read.hpp"       // ReadNorthUp

#include <dephier/dephier.hpp>
#include <cereal/types/utility.hpp>
#include <richdem/common/array2d.hpp>

#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace rd = richdem;
namespace dh = richdem::dephier;
namespace c  = commt;

// Non-intrusive cereal serializer for a Depression, so leaf records can cross the shim to
// rank 0 (eng-doc component 7). Found by ADL (Depression lives in richdem::dephier); does NOT
// modify the published library. Carries every field so the gathered record is a faithful copy.
namespace richdem { namespace dephier {
template<class Ar, class E>
void serialize(Ar &ar, Depression<E> &d){
  ar(d.pit_cell, d.out_cell, d.parent, d.odep, d.geolink, d.pit_elev, d.out_elev,
     d.lchild, d.rchild, d.ocean_parent, d.ocean_linked, d.dep_label,
     d.cell_count, d.dep_vol, d.water_vol, d.total_elevation);
}
template<class Ar, class E>
void serialize(Ar &ar, FloodPlace<E> &p){ ar(p.from, p.cell, p.kind); }
}}
template<class Ar> void serialize(Ar &ar, CutFlats &f){ ar(f.flat, f.winner, f.joined); }
template<class Ar> void serialize(Ar &ar, TileEnds &e){ ar(e.cell, e.label, e.out, e.asks); }

using dh::dh_label_t;
using dh::OCEAN;
using dh::NO_DEP;

// Outlet DB key/value: one entry per depression pair and direction (from, to) -> its lowest sill (cells by global index).
using OutKey = std::pair<dh_label_t,dh_label_t>;
using OutVal = dh::Sill<float,int64_t>;

// ---- small helpers (shared with the in-process stitch; kept identical) ----
static rd::Array2D<float> extract_cols(const rd::Array2D<float> &full, int x0, int x1){
  rd::Array2D<float> t(x1 - x0, full.height());
  t.set_no_data(full.no_data());
  for(int y=0;y<full.height();y++)
    for(int x=x0;x<x1;x++)
      t(x - x0, y) = full(x, y);
  return t;
}

static rd::Array2D<dh_label_t> ocean_labels(const rd::Array2D<float> &dem, float ocean_level){
  rd::Array2D<dh_label_t> label(dem.width(), dem.height(), NO_DEP);
  for(unsigned int i=0;i<dem.size();i++)
    if(dem.is_no_data(i) || dem(i)==ocean_level)
      label(i) = OCEAN;
  return label;
}

// A 1-column perimeter strip: elevation + ocean flag down a seam-edge column. This is the
// message that crosses a rank boundary (cereal-serialized by the shim). Ocean is shipped
// explicitly so the receiver's is_ocean() is bit-identical to the sender's (no re-derivation
// from a possibly-NaN noData sentinel).
struct EdgeStrip {
  std::vector<float>   elev;
  std::vector<uint8_t> ocean;
  std::vector<uint8_t> nodata;   // distinguish a noData cell from an ocean-valued land neighbour
  template<class Ar> void serialize(Ar &ar){ ar(elev, ocean, nodata); }
};

// Outlet-set messages (eng-doc component 4).
//   ResStrip -- a resolved edge column {global label, elevation, noData flag, elevation its water runs
//               on to (TileDrainage::onward_of)}, exchanged so a
//               rank can run Barnes' HandleEdge across its seam without the neighbour's interior.
//   ORec     -- one reduced outlet-DB entry: a depression pair and direction + the lowest sill that
//               water crosses that way. O(#local depression-adjacencies) per rank, not O(N/P).
struct ResStrip{ std::vector<dh_label_t> label; std::vector<float> elev; std::vector<uint8_t> nodata; std::vector<float> onward;
                 template<class Ar> void serialize(Ar &ar){ ar(label,elev,nodata,onward); } };
struct ORec    { dh_label_t from, to; OutVal sill;
                 template<class Ar> void serialize(Ar &ar){ ar(from,to,sill.out_elev,sill.beyond_elev,sill.out_cell,sill.onto_cell); } };

// A rank's per-cell grid slices, gathered to rank 0 under real MPI so the FULL per-cell verification
// (not just the tree) can run there. Array2D has no cereal serializer, so ship the raw row-major data
// + dims. O(N) to rank 0 -- validation-grade only (the algorithm itself never gathers a per-cell field).
struct DistSlice {
  int32_t w=0, h=0;
  std::vector<dh_label_t> label;
  std::vector<int8_t>     fd;
  template<class Ar> void serialize(Ar &ar){ ar(w,h,label,fd); }
};

// Seam exchange + convergence for the per-rank flat resolution (dh_flats.hpp ResolveFlatFlowdirsRelaxedPerRank).
// exch(): send my owned edge columns to my seam neighbours and receive theirs into the halos (CommSend is
// non-blocking in both backends, so send-both-then-recv-both cannot deadlock). any(): OR each rank's
// "changed?" via a gather to rank 0 + broadcast (no collective primitive), which also barriers the round.
struct FlatComm {
  int r, ntiles; bool hasL, hasR; int tL, tR, tChg, tCont;
  template<class T> void exch(std::vector<T>& hL, std::vector<T>& hR,
                              const std::vector<T>& myL, const std::vector<T>& myR){
    if(hasR) c::CommSend(myR, r+1, tR);                 // my right edge -> right neighbour (its left halo)
    if(hasL) c::CommSend(myL, r-1, tL);                 // my left  edge -> left  neighbour (its right halo)
    if(hasL){ c::CommRecv(hL, r-1, tR); }               // left  neighbour's right edge (it sent with tR)
    if(hasR){ c::CommRecv(hR, r+1, tL); }               // right neighbour's left  edge (it sent with tL)
  }
  bool any(bool local){
    if(r==0){ bool a=local; uint8_t o;
      for(int t=1;t<ntiles;t++){ c::CommRecv(o,t,tChg); a = a||(o!=0); }
      uint8_t ao=a?1:0; for(int t=1;t<ntiles;t++) c::CommSend(ao,t,tCont); return a;
    } else { uint8_t lo=local?1:0; c::CommSend(lo,0,tChg); uint8_t ao; c::CommRecv(ao,0,tCont); return ao!=0; }
  }
};

// Message tags for the distributed pipeline (file scope so the stage functions can use them).
enum { TAG_L2R=1, TAG_R2L=2, TAG_COUNT=3, TAG_OFFSET=4,       // strip dirs; count->rank0; offset->rank r
       TAG_CUT_FLATS=5, TAG_ENDS=6, TAG_ANSWERS=7,            // drainage: flats at seams / ends at seams / labels asked for
       TAG_RES_LEFT=8, TAG_ODB_INTRA=9, TAG_ODB_EDGE=10,      // outlets: labeled edge strip / intra-db / edge-db
       TAG_DEPREC=11,                                         // depression records -> rank 0
       TAG_TREE_E=12, TAG_TREE_P=13,                          // Phase D: broadcast tree out_elev / parent
       TAG_MARG_C=14, TAG_MARG_E=15,                          // Phase D: reduce marginal cell_count / total_elev
       TAG_DISTSLICE=16,                                      // gather per-cell grid slices to rank 0 (MPI verify)
       TAG_FLAT_L=17, TAG_FLAT_R=18,                          // ENH-1 per-rank flats: seam field columns (L/R dir)
       TAG_FLAT_CHG=19, TAG_FLAT_CONT=20,                     // ENH-1 per-rank flats: convergence gather / continue
       TAG_COL_L=21, TAG_COL_R=22 };                          // drainage: columns beside a seam (L/R dir)

// Per-rank state + shared environment for the distributed build, so the pipeline reads as a sequence of
// stage(ctx, ...) calls instead of one ~500-line lambda. The environment refs (full/bounds/dims) are
// identical on every rank; the arrays/objects are this rank's own, produced as the stages run. The
// halo-aware accessors (elev/is_ocean, over own columns + the two 1-column halos) are what the
// stages share.
// Per-tile result slot, filled by each rank's ship_for_verify and compared with serial in the verification section.
struct Result {
  rd::Array2D<dh_label_t> label;       // leaf depression of each own cell, by global label
  rd::Array2D<int8_t>     fd;
};

struct RankCtx {
  const rd::Array2D<float>& full;              // environment (same on every rank)
  const std::vector<int>&   bounds;
  int   W, H, ntiles;
  float ocean_level;
  int   r, x0, x1, w;                          // this rank's tile: columns [x0,x1), width w
  rd::Array2D<float>              dem;          // per-rank state, filled as the pipeline runs
  rd::Array2D<dh_label_t>         label;        // global labels
  rd::Array2D<int8_t>             fd;
  rd::Array2D<float>              onward;       // per own cell, the first lower ground that its water comes to
  std::vector<dh::Depression<float>> leaves;    // one for each own pit
  EdgeStrip                       haloL, haloR;

  RankCtx(const rd::Array2D<float>& full_, const std::vector<int>& bounds_, int W_, int H_, int ntiles_,
          float ocean_level_, int rank)
    : full(full_), bounds(bounds_), W(W_), H(H_), ntiles(ntiles_), ocean_level(ocean_level_),
      r(rank), x0(bounds_[rank]), x1(bounds_[rank+1]), w(bounds_[rank+1]-bounds_[rank]) {}

  float elev(int gx,int y) const {
    if(gx>=x0 && gx<x1) return dem(gx-x0,y);
    if(gx==x0-1)        return haloL.elev[y];
    return haloR.elev[y];                       // gx==x1
  }
  bool is_ocean(int gx,int y) const {
    if(gx>=x0 && gx<x1) return dem.is_no_data(gx-x0,y) || dem(gx-x0,y)==ocean_level;
    if(gx==x0-1)        return haloL.ocean[y];
    return haloR.ocean[y];
  }
};

// Stage 1: extract this rank's own columns and exchange 1-column seam-edge halos.
// Fills ctx.dem/haloL/haloR.
static void setup_tile(RankCtx &ctx){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, w=ctx.w, H=ctx.H, ntiles=ctx.ntiles;
  ctx.dem   = extract_cols(ctx.full, x0, x1);              // this rank's own columns only
  // Build this rank's edge strips and exchange with seam neighbours (non-blocking send into the
  // neighbour's inbox, then blocking recv -- no deadlock).
  const auto strip_of = [&](int lc){
    EdgeStrip s; s.elev.resize(H); s.ocean.resize(H); s.nodata.resize(H);
    for(int y=0;y<H;y++){ s.elev[y]=ctx.dem(lc,y); s.ocean[y]=(ctx.dem.is_no_data(lc,y)||ctx.dem(lc,y)==ctx.ocean_level); s.nodata[y]=ctx.dem.is_no_data(lc,y); }
    return s;
  };
  if(r+1<ntiles) c::CommSend(strip_of(w-1), r+1, TAG_L2R);  // my right edge -> r+1's left halo
  if(r-1>=0)     c::CommSend(strip_of(0),   r-1, TAG_R2L);  // my left  edge -> r-1's right halo
  if(r-1>=0)     c::CommRecv(ctx.haloL, r-1, TAG_L2R);      // column x0-1
  if(r+1<ntiles) c::CommRecv(ctx.haloR, r+1, TAG_R2L);      // column x1
}

// Stage 2: give every own cell to its leaf depression (dh_drainage.hpp, which says what crosses the seams and why it is
// enough). Between neighbours, three single columns; to rank 0 and back, records of the cells and flats beside the seams.
// Fills ctx.label, ctx.leaves, and ctx.fd for the cells that have a lower neighbour; flats follow in fix_flowdirs.
static void drain_tile(RankCtx &ctx){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, w=ctx.w, H=ctx.H, ntiles=ctx.ntiles;
  FlatComm seams{r, ntiles, r>0, r<ntiles-1, TAG_COL_L, TAG_COL_R, 0, 0};
  TileDrainage t(x0, x1, ctx.W, H, [&](int x,int y){ return ctx.elev(x,y); }, [&](int x,int y){ return ctx.is_ocean(x,y); });

  { std::vector<float> l, rt; seams.exch(l, rt, t.lowest_at(x0), t.lowest_at(x1-1));
    if(seams.hasL) t.take_lowest(x0-1, l);
    if(seams.hasR) t.take_lowest(x1,  rt); }
  t.find_flats();

  std::vector<dh::flat_c_idx> l, right;
  seams.exch(l, right, t.flats_at(x0), t.flats_at(x1-1));
  std::vector<CutFlats> cut(1, t.cut_flats(right));
  if(r==0){
    cut.resize(ntiles);
    for(int k=1;k<ntiles;k++) c::CommRecv(cut[k], k, TAG_CUT_FLATS);
    JoinFlats(cut);
    for(int k=1;k<ntiles;k++) c::CommSend(cut[k], k, TAG_CUT_FLATS);
  } else { c::CommSend(cut[0], 0, TAG_CUT_FLATS); c::CommRecv(cut[0], 0, TAG_CUT_FLATS); }
  t.take_winners(cut[0].flat, cut[0].winner);
  t.find_places();

  { std::vector<FlatPlace> pl, pr; seams.exch(pl, pr, t.places_at(x0), t.places_at(x1-1));
    if(seams.hasL) t.take_places(x0-1, pl);
    if(seams.hasR) t.take_places(x1,   pr); }
  t.choose();

  // Number the pits over all tiles: counts to rank 0, offsets back
  dh_label_t offset = 1;
  if(r==0){
    dh_label_t next = 1 + t.pits.size();
    for(int k=1;k<ntiles;k++){ dh_label_t n; c::CommRecv(n, k, TAG_COUNT); c::CommSend(next, k, TAG_OFFSET); next += n; }
  } else { c::CommSend((dh_label_t)t.pits.size(), 0, TAG_COUNT); c::CommRecv(offset, 0, TAG_OFFSET); }

  std::vector<TileEnds> ends(1, t.ends(offset));
  std::vector<dh_label_t> answers;
  const auto asks = ends[0].asks;
  if(r==0){
    ends.resize(ntiles);
    for(int k=1;k<ntiles;k++) c::CommRecv(ends[k], k, TAG_ENDS);
    auto all = JoinDrainage(ends);
    for(int k=1;k<ntiles;k++) c::CommSend(all[k], k, TAG_ANSWERS);
    answers = std::move(all[0]);
  } else { c::CommSend(ends[0], 0, TAG_ENDS); c::CommRecv(answers, 0, TAG_ANSWERS); }
  t.finish(asks, answers);

  ctx.label = rd::Array2D<dh_label_t>(w,H);
  ctx.fd    = rd::Array2D<int8_t>(w,H,rd::NO_FLOW);
  ctx.onward= rd::Array2D<float>(w,H);
  for(int y=0;y<H;y++) for(int x=0;x<w;x++){ ctx.label(x,y)=t.label_of(x0+x,y); ctx.fd(x,y)=t.direction_of(x0+x,y); ctx.onward(x,y)=t.onward_of(x0+x,y); }
  for(const auto pit : t.pits){
    auto &d = ctx.leaves.emplace_back();
    d.pit_cell  = pit;
    d.pit_elev  = ctx.elev(pit%ctx.W, pit/ctx.W);
    d.dep_label = offset++;
  }
}

// Stage 3: distributed outlet set (eng-doc component 4). Build this tile's intra-tile outlet DB and
// its RIGHT-seam edge DB (via the shared dh_outlets scan), then gather to rank 0 and merge all intra
// then all edge in rank order (matching the stitch's outlet order) into outlet_db_dist.
static void build_outlets(RankCtx &ctx, std::map<OutKey,OutVal> &outlet_db_dist){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, W=ctx.W, H=ctx.H, ntiles=ctx.ntiles;
  auto& dem=ctx.dem; auto& own_label=ctx.label; const auto& bounds=ctx.bounds;
    c::CommBarrier();
    const auto onward_own = [&](int x,int y){ return ctx.onward(x-x0,y); };   // over own columns
    // Intra-tile outlet DB via the shared scan (dh_outlets.hpp, ENH-5): adjacencies whose neighbour is in
    // THIS tile (own columns only). Accessors take GLOBAL (x,y) and map to this tile's local arrays.
    OutletDB<int64_t> myintra;
    {
      const auto label  = [&](int x,int y){ return own_label(x-x0,y); };
      const auto elev   = [&](int x,int y){ return dem(x-x0,y); };
      const auto cidx   = [&](int x,int y){ return (int64_t)y*W+x; };
      const auto nodata = [&](int x,int y){ return dem.is_no_data(x-x0,y); };
      OutletScanIntra(myintra, x0, x1, W, H, label, elev, cidx, nodata, onward_own,
                        [&](int /*x*/,int nx){ return nx>=x0 && nx<x1; });  // same tile == own columns
    }
    // HandleEdge across seams: send my LEFT edge column (resolved) to r-1; each rank runs the
    // match for its RIGHT seam using the neighbour's LEFT-edge strip. O(H) per seam.
    if(r>0){
      ResStrip s; s.label.resize(H); s.elev.resize(H); s.nodata.resize(H); s.onward.resize(H);
      for(int y=0;y<H;y++){ s.label[y]=own_label(0,y); s.elev[y]=dem(0,y); s.nodata[y]=dem.is_no_data(0,y); s.onward[y]=onward_own(x0,y); }
      c::CommSend(s, r-1, TAG_RES_LEFT);
    }
    OutletDB<int64_t> myedgedb;
    if(r<ntiles-1){
      ResStrip nbr; c::CommRecv(nbr, r+1, TAG_RES_LEFT);
      const int cA=x1-1, cB=bounds[r+1];                        // own right edge / neighbour left edge (x1)
      // Side A = my own right-edge column (local arrays); side B = the neighbour's exchanged LEFT-edge strip.
      OutletScanSeam(myedgedb, H,
        [&](int y){return own_label(cA-x0,y);},[&](int y){return dem(cA-x0,y);},[&](int y){return (int64_t)y*W+cA;},[&](int y){return dem.is_no_data(cA-x0,y);},[&](int y){return onward_own(cA,y);},
        [&](int y){return nbr.label[y];},    [&](int y){return nbr.elev[y];}, [&](int y){return (int64_t)y*W+cB;},[&](int y){return (bool)nbr.nodata[y];},[&](int y){return nbr.onward[y];});
    }
    // Gather per-rank DBs to rank 0; merge all intra (rank order), then all edge (rank order),
    // matching the stitch's "all intra-tile, then all seams" outlet order.
    const auto to_vec=[&](const std::map<OutKey,OutVal> &db){
      std::vector<ORec> v; v.reserve(db.size());
      for(const auto &kv : db) v.push_back({ kv.first.first, kv.first.second, kv.second });
      return v;
    };
    std::vector<ORec> intra_vec=to_vec(myintra.db), edge_vec=to_vec(myedgedb.db);
    if(r==0){
      std::vector<std::vector<ORec>> intra_all(ntiles), edge_all(ntiles);
      intra_all[0]=intra_vec; edge_all[0]=edge_vec;
      for(int t=1;t<ntiles;t++){ c::CommRecv(intra_all[t],t,TAG_ODB_INTRA); c::CommRecv(edge_all[t],t,TAG_ODB_EDGE); }
      std::map<OutKey,OutVal> gdb;
      const auto mrg=[&](const ORec &rc){ dh::KeepLowestSill(gdb, OutKey(rc.from,rc.to), rc.sill); };
      for(int t=0;t<ntiles;t++) for(const auto &rc:intra_all[t]) mrg(rc);
      for(int t=0;t<ntiles;t++) for(const auto &rc:edge_all[t]) mrg(rc);
      outlet_db_dist = std::move(gdb);
    } else {
      c::CommSend(intra_vec, 0, TAG_ODB_INTRA);
      c::CommSend(edge_vec,  0, TAG_ODB_EDGE);
    }
}

// Stage 4: gather the leaf depressions to rank 0 (eng-doc component 7), which places them by their labels.
static void gather_leaves(RankCtx &ctx, dh::DepressionHierarchy<float> &Gdist){
  if(ctx.r!=0){ c::CommSend(ctx.leaves, 0, TAG_DEPREC); return; }
  Gdist.emplace_back();                                         // the ocean, as in FloodAndAssignDepressions
  Gdist[0].pit_elev  = -std::numeric_limits<float>::infinity();
  Gdist[0].dep_label = OCEAN;
  Gdist.insert(Gdist.end(), ctx.leaves.begin(), ctx.leaves.end());
  for(int t=1;t<ctx.ntiles;t++){                                // labels run on from tile to tile
    std::vector<dh::Depression<float>> v; c::CommRecv(v, t, TAG_DEPREC);
    Gdist.insert(Gdist.end(), v.begin(), v.end());
  }
}

// Stage 5: Phase C (rank 0, grid-free assembly) + distributed Phase D (marginal volumes). Rank 0
// assembles the hierarchy from the gathered records + distributed outlet set, then broadcasts the
// light tree (out_elev + parent per node). Each rank computes the marginal (cell_count,
// total_elevation) contribution of ITS OWN cells -- the exact per-cell walk-up of
// CalculateMarginalVolumes, but tile-local -- and the O(#deps) partials reduce to rank 0, which
// applies them and runs the grid-free CalculateTotalVolumes. No rank but the owner reads any cell,
// so the last full-grid dependency (Phase D) is now distributed.
static void construct_hierarchy_and_volumes(RankCtx &ctx, std::map<OutKey,OutVal> &outlet_db_dist,
                                            dh::DepressionHierarchy<float> &Gdist){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, H=ctx.H, ntiles=ctx.ntiles;
  auto& dem=ctx.dem; auto& own_label=ctx.label;
    c::CommBarrier();
    std::vector<float>      tree_out_elev;
    std::vector<dh_label_t> tree_parent;
    if(r==0){
      std::vector<dh::Outlet<float>> outlets;
      for(const auto &kv : outlet_db_dist)
        outlets.emplace_back(kv.first.first, kv.first.second,
          dh::Sill<float,dh::flat_c_idx>{kv.second.out_elev, kv.second.beyond_elev, (dh::flat_c_idx)kv.second.out_cell, (dh::flat_c_idx)kv.second.onto_cell});
      dh::ConstructHierarchy<float>(Gdist, outlets);   // grid-free; grows Gdist with meta nodes
      const dh_label_t T = Gdist.size();
      tree_out_elev.resize(T); tree_parent.resize(T);
      for(dh_label_t i=0;i<T;i++){ tree_out_elev[i]=Gdist[i].out_elev; tree_parent[i]=Gdist[i].ocean_parent ? OCEAN : Gdist[i].parent; }   // as CalculateMarginalVolumes climbs
      for(int t=1;t<ntiles;t++){ c::CommSend(tree_out_elev,t,TAG_TREE_E); c::CommSend(tree_parent,t,TAG_TREE_P); }
    } else {
      c::CommRecv(tree_out_elev, 0, TAG_TREE_E);
      c::CommRecv(tree_parent,   0, TAG_TREE_P);
    }
    const dh_label_t T = tree_out_elev.size();
    const dh::HolderOfCell<float> holder(tree_parent, tree_out_elev);   // each rank builds its own, from what rank 0 sent
    std::vector<uint32_t> dcount(T, 0);
    std::vector<double>   delev (T, 0.0);
    for(int y=0;y<H;y++) for(int gx=x0;gx<x1;gx++){             // this rank's own cells only
      if(dem.is_no_data(gx-x0,y)) continue;
      const float me = dem(gx-x0,y);
      const dh_label_t cl = holder(own_label(gx-x0,y), me);             // the depression that holds it
      if(cl==OCEAN) continue;
      dcount[cl]++; delev[cl]+=me;
    }
    if(r==0){
      for(int t=1;t<ntiles;t++){
        std::vector<uint32_t> dc; std::vector<double> de;
        c::CommRecv(dc,t,TAG_MARG_C); c::CommRecv(de,t,TAG_MARG_E);
        for(dh_label_t i=0;i<T;i++){ dcount[i]+=dc[i]; delev[i]+=de[i]; }
      }
      for(dh_label_t i=0;i<T;i++){ Gdist[i].cell_count += dcount[i]; Gdist[i].total_elevation += delev[i]; }
      dh::CalculateTotalVolumes<float>(Gdist);                 // grid-free rollup
    } else {
      c::CommSend(dcount,0,TAG_MARG_C); c::CommSend(delev,0,TAG_MARG_E);
    }
}

// Stage 6: flow directions on this tile's flats (ENH-1): three monotone relaxations with a one-column seam exchange per round
// and an all-reduce to stop. Bit-identical to resolve_flats on the full grid.
static void fix_flowdirs(RankCtx &ctx){
  FlatComm fc{ctx.r, ctx.ntiles, ctx.r>0, ctx.r<ctx.ntiles-1, TAG_FLAT_L, TAG_FLAT_R, TAG_FLAT_CHG, TAG_FLAT_CONT};
  ResolveFlatFlowdirsRelaxedPerRank(ctx.dem, ctx.fd, fc);
}

// Stage 7: put this rank's results into its dist[] slot (ranks write disjoint slots) and barrier.
static void ship_for_verify(RankCtx &ctx, std::vector<Result> &dist){
  dist[ctx.r].label = std::move(ctx.label);
  dist[ctx.r].fd    = std::move(ctx.fd);
  c::CommBarrier();
}

static void print_usage(const char *prog){
  std::cout <<
    "Usage: "<<prog<<" <Input DEM> <Ocean Level> <Split Cols>\n"
    "\n"
    "Distributed DepressionHierarchy over a column-tiled DEM (one rank per tile),\n"
    "validated cell-for-cell against a full-grid serial oracle.\n"
    "\n"
    "Positional arguments:\n"
    "  <Input DEM>      Raster readable by GDAL.\n"
    "  <Ocean Level>    Elevation at/below which a cell (or any NoData cell) is ocean\n"
    "                   / base level.\n"
    "  <Split Cols>     Comma-separated interior column indices to cut into tiles\n"
    "                   (e.g. \"2,4,6\" -> 4 tiles). Under real MPI launch with\n"
    "                   `mpirun -np <ntiles>`.\n"
    "\n"
    "The result does not depend on the splits and equals the serial build's.\n";
}

int main(int argc, char **argv){
  if(argc>=2){ const std::string a1=argv[1]; if(a1=="-h" || a1=="--help"){ print_usage(argv[0]); return 0; } }
  commt::CommStartup();                      // process lifecycle (MPI_Init; no-op for the shim). Must
                                             // precede any CommRank/Size. Matched CommShutdown at the ends.
  if(argc!=4){
    print_usage(argv[0]);
    commt::CommShutdown();
    return -1;
  }
  const std::string in_name     = argv[1];
  const float       ocean_level = std::stod(argv[2]);

  rd::Array2D<float> full = ReadNorthUp(in_name);
  const int W = full.width(), H = full.height();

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
  bounds.push_back(W);
  const int ntiles = bounds.size() - 1;

#ifdef DH_USE_MPI
  if(ntiles != commt::CommSize()){
    if(commt::CommRank()==0)
      std::cerr<<"error: "<<ntiles<<" tiles from the split but "<<commt::CommSize()
               <<" MPI ranks; launch with `mpirun -np "<<ntiles<<"`\n";
    commt::CommShutdown();
    return 1;
  }
#endif

  // Split columns must be strictly increasing and interior to the grid, else a tile would
  // extend past the DEM (out-of-grid read). Fail cleanly rather than abort.
  for(size_t i=1;i+1<bounds.size();i++)
    if(bounds[i]<=bounds[i-1] || bounds[i]>=W){
      std::cerr<<"error: split column "<<bounds[i]<<" is out of range (0 < col < width="<<W
               <<") or not strictly increasing\n";
      return -1;
    }

  const auto is_ocean_full = [&](int x,int y){ return full.is_no_data(x,y) || full(x,y)==ocean_level; };
  std::vector<Result> dist(ntiles);

  // ---- DISTRIBUTED: one thread-rank per tile, each holding a 1-column halo ----
  std::map<OutKey,OutVal>         outlet_db_dist;             // rank 0's merged outlet DB (read in verify)
  dh::DepressionHierarchy<float>  Gdist;                      // rank 0's assembled global hierarchy (leaves)

  // The per-rank pipeline: build a RankCtx, then run the stages in order. Each stage reads/writes
  // ctx members (and the rank-0 aggregates passed by reference); no rank reads a foreign tile
  // interior. This is a straight transcription of the eng-doc component order.
  auto rank_main = [&](){
    RankCtx ctx(full, bounds, W, H, ntiles, ocean_level, c::CommRank());

    setup_tile(ctx);                              // own columns, halo exchange
    drain_tile(ctx);                              // every own cell's leaf depression (ctx.label, ctx.leaves)
    build_outlets(ctx, outlet_db_dist);           // intra + seam outlet DBs, merged to rank 0
    gather_leaves(ctx, Gdist);                    // leaf records -> rank 0's Gdist
    construct_hierarchy_and_volumes(ctx, outlet_db_dist, Gdist);  // Phase C + distributed Phase D volumes
    fix_flowdirs(ctx);                            // flow directions on flats (ctx.fd)
    ship_for_verify(ctx, dist);                   // write this rank's dist[] slot + final barrier
  };
  c::CommInit(ntiles, rank_main);

#ifdef DH_USE_MPI
  // Real MPI: each rank has only its own dist[] slot (separate address spaces). Gather every rank's
  // per-cell grid slices to rank 0 so the FULL per-cell verification below runs under real MPI, not
  // just the tree. Non-zero ranks ship their slice and exit; rank 0 fills dist[] and verifies.
  if(commt::CommRank()!=0){
    const auto &R = dist[commt::CommRank()];
    DistSlice s; s.w=R.label.width(); s.h=R.label.height(); const int nn=s.w*s.h;
    s.label.resize(nn); s.fd.resize(nn);
    for(int i=0;i<nn;i++){ s.label[i]=R.label(i); s.fd[i]=R.fd(i); }
    c::CommSend(s, 0, TAG_DISTSLICE);
    commt::CommShutdown();
    return 0;
  }
  for(int t=1;t<ntiles;t++){
    DistSlice s; c::CommRecv(s, t, TAG_DISTSLICE);
    auto &R = dist[t]; const int nn=s.w*s.h;
    R.label=rd::Array2D<dh_label_t>(s.w,s.h); R.fd=rd::Array2D<int8_t>(s.w,s.h);
    for(int i=0;i<nn;i++){ R.label(i)=s.label[i]; R.fd(i)=s.fd[i]; }
  }
#endif

  // ---- verify against serial on the full grid: labels and flow directions cell by cell, then the tree ----
  rd::Array2D<dh_label_t> label(W, H, OCEAN);
  rd::Array2D<int8_t>     fd(W, H, rd::NO_FLOW);
  for(int t=0;t<ntiles;t++) for(int y=0;y<H;y++) for(int x=bounds[t];x<bounds[t+1];x++){
    label(x,y) = dist[t].label(x-bounds[t],y);
    fd(x,y)    = dist[t].fd(x-bounds[t],y);
  }
  SerialBuild serial{ocean_labels(full, ocean_level), rd::Array2D<int8_t>(W, H, rd::NO_FLOW), {}};
  serial.deps = dh::GetDepressionHierarchy<float,rd::Topology::D8>(full, serial.label, serial.fd);
  const auto &S = serial.deps;
  const std::string about = in_name+" ranks="+std::to_string(ntiles);
  const bool labels_ok  = CheckLabels  ("MPI-LABEL", about, serial, Gdist, label);
  const bool flowdir_ok = CheckFlowdirs("MPI-FLOWDIR", about, full, serial, is_ocean_full, fd);

  const std::string sig_dist = dhtest::canonicalize(Gdist);
  const std::string sig_serial = dhtest::canonicalize(S);
  const auto iv_d = dhtest::invariants(Gdist);
  const auto iv_s = dhtest::invariants(S);
  const bool tree_ok = (sig_dist==sig_serial);
  std::cout<<(tree_ok ? "MPI-TREE-MATCH " : "MPI-TREE-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" nodes(serial="<<iv_s.n_nodes<<" dist="<<iv_d.n_nodes<<")"
           <<" total_dep_vol(serial="<<iv_s.total_dep_vol<<" dist="<<iv_d.total_dep_vol<<")\n";

  // The node count, for a tree that differs from serial's: with as many depressions, only their order in the tree differs.
  const bool decomp_ok = (iv_d.n_nodes == iv_s.n_nodes);
  std::cout<<(decomp_ok ? "MPI-DECOMP-CORRECT " : "MPI-DECOMP-INCORRECT ")<<in_name
           <<" ranks="<<ntiles<<" nodes(serial="<<iv_s.n_nodes<<" dist="<<iv_d.n_nodes<<")\n";

  // The total depression volume. The tolerance is for the ranks' order of summation. An open depression makes it infinite.
  const double v_s = iv_s.total_dep_vol, v_d = iv_d.total_dep_vol;
  const bool vol_ok = std::isfinite(v_s) && std::isfinite(v_d) &&
                      std::fabs(v_d - v_s) <= 1e-6 * std::max(1.0, std::fabs(v_s));
  std::cout<<(vol_ok ? "MPI-VOL-MATCH " : "MPI-VOL-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" total_dep_vol(serial="<<v_s<<" dist="<<v_d<<")\n";

  const int rc = (tree_ok && labels_ok && flowdir_ok) ? 0 : 1;
  commt::CommShutdown();                      // process lifecycle (MPI_Finalize; no-op for the shim)
  return rc;
}
