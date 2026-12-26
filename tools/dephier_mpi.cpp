// dephier_mpi -- distributed DepressionHierarchy on the thread-comm shim (comm_thread.hpp),
// the no-cluster validation transport that ports to real MPI unchanged. Built incrementally,
// each increment diffed against an in-process oracle exactly as tools/dephier_stitch.cpp was.
//
// Design principle (Wickert): keep everything LOCAL as much as possible -- each rank owns one
// tile, runs on its own columns, and only 1-cell perimeter strips cross a seam. Nothing gathers
// a per-cell field to rank 0; only the O(boundary) linkage and (later) the meta-tree do. This
// mirrors richdem's parallel_priority_flood, which writes each filled tile to disk itself and
// ships only its edge/graph up (main.cpp:328 saveGDAL vs :654 CommSend(job1)).
//
// INCREMENT 1 (this file): per-rank Phase A/B with a halo-exchanged BOUNDARY pre-label.
//   * component 2 (per-rank FloodAndAssignDepressions) + component 3 (perimeter-strip exchange) of the plan.
//   * Each rank extracts its own DEM columns, exchanges its 1-column edge elevations with its
//     seam neighbours via the shim, computes the BOUNDARY pre-label from own+halo columns
//     (no full grid), and runs FloodAndAssignDepressions locally.
//   * ORACLE: the same per-tile FloodAndAssignDepressions but with BOUNDARY computed from the FULL grid (the
//     tools/dephier_stitch.cpp per-tile step). The distributed label+fd must be bit-identical.
//   Verifies: (a) the shim moves DH edge strips across a multi-rank line with no deadlock, and
//   (b) BOUNDARY-from-a-1-column-halo == BOUNDARY-from-the-full-grid (the local-first claim).

// Comm backend: the thread shim (in-process validation) by default, or real MPI when built with
// -DDH_USE_MPI (one rank per process; launch with `mpirun -np <ntiles>`). Both expose the same
// commt API, so the algorithm code below is identical -- only the transport and driver differ.
#ifdef DH_USE_MPI
#include "tools/comm_mpi.hpp"
#else
#include "tools/comm_thread.hpp"
#endif
#include "dh_canonical.hpp"   // dhtest::canonicalize / invariants (shared with the stitch)
#include "dh_collapse.hpp"    // CollapseSeamArtifacts            (shared with the stitch)
#include "dh_flats.hpp"       // ResolveFlatFlowdirs[_*]        (shared with the stitch)
#include "dh_outlets.hpp"     // OutletDB / outlet_scan_*         (shared with the stitch, ENH-5)

#include <dephier/dephier.hpp>
#include <richdem/common/Array2D.hpp>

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
}}

using dh::dh_label_t;
using dh::OCEAN;
using dh::NO_DEP;
using dh::BOUNDARY;

// Outlet DB key/value: one entry per depression pair and direction (from, to) -> its lowest sill (cells by global index).
using OutKey = std::pair<dh_label_t,dh_label_t>;
using OutVal = dh::Sill<float,int64_t>;

// ---- small helpers (shared with the in-process stitch; kept identical) ----
static rd::Array2D<float> extract_cols(const rd::Array2D<float> &full, int x0, int x1){
  rd::Array2D<float> t(x1 - x0, full.height());
  t.setNoData(full.noData());
  for(int y=0;y<full.height();y++)
    for(int x=x0;x<x1;x++)
      t(x - x0, y) = full(x, y);
  return t;
}

static rd::Array2D<dh_label_t> ocean_labels(const rd::Array2D<float> &dem, float ocean_level){
  rd::Array2D<dh_label_t> label(dem.width(), dem.height(), NO_DEP);
  for(unsigned int i=0;i<dem.size();i++)
    if(dem.isNoData(i) || dem(i)==ocean_level)
      label(i) = OCEAN;
  return label;
}

// Local label -> global label. Sentinels (OCEAN, BOUNDARY) are global as-is; a real local
// depression k maps to offset+(k-1). Identical to Tile::g() in the stitch. Used by both the
// oracle section and the distributed rank stages.
static dh_label_t gmap(dh_label_t local, dh_label_t offset){
  if(local==OCEAN || local==BOUNDARY) return local;
  return offset + (local - 1);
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

// Conduit resolution messages (eng-doc section 2), all keyed on a global (gx,gy) cell.
//   LWRec  -- a BOUNDARY cell's Phase-1 result: a terminal GLOBAL label, or an EXIT to a
//             cross-seam cell (ex,ey). One per BOUNDARY cell (O(boundary) per rank).
//   CellLab-- (gx,gy)->global label; used both for shipping a rank's edge-column labels
//             (so rank 0 can read an EXIT target's label) and for scattering resolved labels.
struct LWRec  { int32_t gx,gy; uint8_t terminal; dh_label_t label; int32_t ex,ey;
                template<class Ar> void serialize(Ar &ar){ ar(gx,gy,terminal,label,ex,ey); } };
struct CellLab{ int32_t gx,gy; dh_label_t label;
                template<class Ar> void serialize(Ar &ar){ ar(gx,gy,label); } };

// Outlet-set messages (eng-doc component 4).
//   ResStrip -- a resolved edge column {global label, elevation, noData flag, elevation its water runs
//               on to (OnwardElev, which needs the neighbour's next column)}, exchanged so a
//               rank can run Barnes' HandleEdge across its seam without the neighbour's interior.
//   ORec     -- one reduced outlet-DB entry: a depression pair and direction + the lowest sill that
//               water crosses that way. O(#local depression-adjacencies) per rank, not O(N/P).
struct ResStrip{ std::vector<dh_label_t> label; std::vector<float> elev; std::vector<uint8_t> nodata; std::vector<float> onward;
                 template<class Ar> void serialize(Ar &ar){ ar(label,elev,nodata,onward); } };
struct ORec    { dh_label_t from, to; OutVal sill;
                 template<class Ar> void serialize(Ar &ar){ ar(from,to,sill.out_elev,sill.beyond_elev,sill.out_cell); } };

// A rank's per-cell grid slices, gathered to rank 0 under real MPI so the FULL per-cell verification
// (not just the tree) can run there. Array2D has no cereal serializer, so ship the raw row-major data
// + dims. O(N) to rank 0 -- validation-grade only (the algorithm itself never gathers a per-cell field).
struct DistSlice {
  int32_t w=0, h=0; int32_t nboundary=0, ndep=0; dh_label_t offset=0;
  std::vector<dh_label_t> label, glab, glab_pc;
  std::vector<int8_t>     fd, gfix;
  template<class Ar> void serialize(Ar &ar){ ar(w,h,nboundary,ndep,offset,label,glab,glab_pc,fd,gfix); }
};

// ENH-8 wire types. Band: a contiguous run of global columns [g0,g0+n) with elevation, ocean flag, and
// pre-reconciliation glab -- relayed between neighbours to grow a rank's flat-replay halo. RbLeaf below.
struct Band   { int32_t g0=0, n=0; std::vector<float> e; std::vector<uint8_t> o; std::vector<dh_label_t> g;
                template<class Ar> void serialize(Ar &ar){ ar(g0,n,e,o,g); } };
// RbLeaf: for the stitch-style canonicalisation -- pairs (rb, leaf) where rb is a replay basin's PIT global
// cell index and leaf a global depression label whose pit lies in that basin. Gathered to rank 0 to pick the
// survivor (min leaf per rb) and its true-pit stamp, then broadcast back so every rank maps its own cells.
struct RbLeaf { std::vector<int64_t> rb; std::vector<dh_label_t> leaf;
                template<class Ar> void serialize(Ar &ar){ ar(rb,leaf); } };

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
       TAG_LW=5, TAG_EDGE=6, TAG_RESOLVED=7,                  // conduit: Phase-1 recs / edge labels / results
       TAG_RES_LEFT=8, TAG_ODB_INTRA=9, TAG_ODB_EDGE=10,      // outlets: resolved edge strip / intra-db / edge-db
       TAG_DEPREC=11,                                         // depression records -> rank 0
       TAG_TREE_E=12, TAG_TREE_P=13,                          // Phase D: broadcast tree out_elev / parent
       TAG_MARG_C=14, TAG_MARG_E=15,                          // Phase D: reduce marginal cell_count / total_elev
       TAG_DISTSLICE=16,                                      // gather per-cell grid slices to rank 0 (MPI verify)
       TAG_FLAT_L=17, TAG_FLAT_R=18,                          // ENH-1 per-rank flats: seam field columns (L/R dir)
       TAG_FLAT_CHG=19, TAG_FLAT_CONT=20,                     // ENH-1 per-rank flats: convergence gather / continue
       TAG_HALO_L=23, TAG_HALO_R=24,                          // ENH-8: chained halo band (L/R dir; dem+glab+ocean)
       TAG_HALO_CHG=25, TAG_HALO_CONT=26,                     // ENH-8: convergence all-reduce (2-stable)
       TAG_REP=27, TAG_FLREL=28 };                            // ENH-8: rb->leaf survivor gather/bcast; used-label + densify map

// Per-rank state + shared environment for the distributed build, so the pipeline reads as a sequence of
// stage(ctx, ...) calls instead of one ~500-line lambda. The environment refs (full/bounds/dims) are
// identical on every rank; the arrays/objects are this rank's own, produced as the stages run. The
// halo-aware accessors (elev/is_ocean/drain_local, over own columns + the two 1-column halos) and tile_of
// are the utilities the stages share.
// Per-tile result slot: the tile's grids + counts, filled by the oracle loop and by each rank's
// ship_for_verify, then compared cell-for-cell in the verification section.
struct Result {
  rd::Array2D<dh_label_t> label;      // tile-LOCAL labels (OCEAN/BOUNDARY sentinels + local deps)
  rd::Array2D<int8_t>     fd;
  rd::Array2D<dh_label_t> glab;        // tile slice remapped into the GLOBAL namespace (pre-conduit)
  rd::Array2D<dh_label_t> glab_pc;     // same, after conduit resolution (BOUNDARY cells resolved)
  rd::Array2D<int8_t>     gfix;        // tile flood flowdirs with the seam fix-up applied (pre-flats)
  int        nboundary = 0;
  int        ndep      = 0;            // local depressions, excl. ocean node 0 (deps.size()-1)
  dh_label_t offset    = 0;            // this tile's global label offset (prefix sum)
};

struct RankCtx {
  const rd::Array2D<float>& full;              // environment (same on every rank)
  const std::vector<int>&   bounds;
  int   W, H, ntiles;
  float ocean_level;
  int   halo_cap;
  int   r, x0, x1, w;                          // this rank's tile: columns [x0,x1), width w
  rd::Array2D<float>              dem;          // per-rank state, filled as the pipeline runs
  rd::Array2D<dh_label_t>         label, glab, glab_pc;
  rd::Array2D<int8_t>             fd, gfix;
  dh::DepressionHierarchy<float>  deps;
  std::vector<dh::Outlet<float>>  outlets;
  dh_label_t                      myoffset = 1;
  int                             nboundary = 0;   // BOUNDARY cells pre-labelled (for verification)
  std::vector<int>                seam_cols;        // this tile's internal-seam edge columns
  EdgeStrip                       haloL, haloR;
  // Flat-label reconciliation (ENH-8) results, produced in reconcile_flats and consumed in
  // gather_and_assemble (rank 0 only; empty when DH_FLAT_PARTITION_REPLAY is off).
  std::vector<dh_label_t>         fl_relabel;       // old global label -> dense survivor id, or NO_VALUE if dropped
  dh_label_t                      fl_ndense = 0;    // compacted node count (survivors + ocean)
  std::map<dh_label_t,int64_t>    fl_pitstamp;      // survivor global label -> true pit global cell (stitch-style stamp)

  RankCtx(const rd::Array2D<float>& full_, const std::vector<int>& bounds_, int W_, int H_, int ntiles_,
          float ocean_level_, int halo_cap_, int rank)
    : full(full_), bounds(bounds_), W(W_), H(H_), ntiles(ntiles_), ocean_level(ocean_level_),
      halo_cap(halo_cap_), r(rank), x0(bounds_[rank]), x1(bounds_[rank+1]), w(bounds_[rank+1]-bounds_[rank]) {}

  int tile_of(int x) const { int t=0; while(t+1<(int)bounds.size() && x>=bounds[t+1]) t++; return t; }
  float elev(int gx,int y) const {
    if(gx>=x0 && gx<x1) return dem(gx-x0,y);
    if(gx==x0-1)        return haloL.elev[y];
    return haloR.elev[y];                       // gx==x1
  }
  bool is_ocean(int gx,int y) const {
    if(gx>=x0 && gx<x1) return dem.isNoData(gx-x0,y) || dem(gx-x0,y)==ocean_level;
    if(gx==x0-1)        return haloL.ocean[y];
    return haloR.ocean[y];
  }
  // Lowest strictly-downhill in-window neighbour (own cols + halos); <= so the higher-index tie wins,
  // matching the flood's radix pop order. to_ocean set if any neighbour is ocean.
  bool drain_local(int gx,int y,int &lx,int &ly,bool &to_ocean) const {
    const float focal = elev(gx,y);
    float best = std::numeric_limits<float>::infinity(); bool found=false; to_ocean=false;
    for(int dy=-1;dy<=1;dy++) for(int dx=-1;dx<=1;dx++){
      if(!dx && !dy) continue;
      const int nx=gx+dx, ny=y+dy;
      if(nx<0||nx>=W||ny<0||ny>=H) continue;
      if(is_ocean(nx,ny)){ to_ocean=true; continue; }
      const float e = elev(nx,ny);
      if(e >= focal) continue;
      if(e <= best){ best=e; lx=nx; ly=ny; found=true; }
    }
    return found;
  }
};

// Stage 1: extract this rank's own columns, label ocean, exchange 1-column seam-edge halos, and
// pre-label seam cells that drain across (but not to ocean) as BOUNDARY so they seed as provisional
// exterior in the flood (never spurious pits). Fills ctx.dem/label/haloL/haloR/nboundary.
static void setup_tile(RankCtx &ctx){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, w=ctx.w, H=ctx.H, ntiles=ctx.ntiles;
  ctx.dem   = extract_cols(ctx.full, x0, x1);              // this rank's own columns only
  ctx.label = ocean_labels(ctx.dem, ctx.ocean_level);
  // Build this rank's edge strips and exchange with seam neighbours (non-blocking send into the
  // neighbour's inbox, then blocking recv -- no deadlock).
  const auto strip_of = [&](int lc){
    EdgeStrip s; s.elev.resize(H); s.ocean.resize(H); s.nodata.resize(H);
    for(int y=0;y<H;y++){ s.elev[y]=ctx.dem(lc,y); s.ocean[y]=(ctx.dem.isNoData(lc,y)||ctx.dem(lc,y)==ctx.ocean_level); s.nodata[y]=ctx.dem.isNoData(lc,y); }
    return s;
  };
  if(r+1<ntiles) c::CommSend(strip_of(w-1), r+1, TAG_L2R);  // my right edge -> r+1's left halo
  if(r-1>=0)     c::CommSend(strip_of(0),   r-1, TAG_R2L);  // my left  edge -> r-1's right halo
  if(r-1>=0)     c::CommRecv(ctx.haloL, r-1, TAG_L2R);      // column x0-1
  if(r+1<ntiles) c::CommRecv(ctx.haloR, r+1, TAG_R2L);      // column x1

  ctx.seam_cols.clear();
  if(r>0)        ctx.seam_cols.push_back(x0);
  if(r<ntiles-1) ctx.seam_cols.push_back(x1-1);
  ctx.nboundary = 0;
  for(int gc : ctx.seam_cols)
    for(int y=0;y<H;y++){
      const int lc = gc - x0;
      if(ctx.label(lc,y)!=NO_DEP) continue;
      int lx,ly; bool to_ocean;
      if(ctx.drain_local(gc,y,lx,ly,to_ocean) && !to_ocean && ctx.tile_of(lx)!=r){ ctx.label(lc,y)=BOUNDARY; ctx.nboundary++; }
    }
}

// Stage 2: flood this tile (Phase A/B/C on its own columns). Fills ctx.fd/deps/outlets.
static void flood_tile(RankCtx &ctx){
  ctx.fd = rd::Array2D<int8_t>(ctx.dem.width(), ctx.dem.height(), rd::NO_FLOW);
  dh::FloodAndAssignDepressions<float,rd::Topology::D8>(ctx.dem, ctx.label, ctx.fd, ctx.deps, ctx.outlets, /*permit_without_baselevel_seed=*/true);
}

// Stage 3: namespace remap (eng-doc component 6): gather per-tile depression counts to rank 0,
// prefix-sum into global offsets, scatter each rank its offset. This is the shim analogue of
// MPI_Allgather(count) + prefix sum -- O(ntiles) tiny messages, no per-cell data. Sets ctx.myoffset;
// rank 0 also writes n_global_r0 (1 + total depressions across tiles).
static void remap_namespace(RankCtx &ctx, dh_label_t &n_global_r0){
  const int r=ctx.r, ntiles=ctx.ntiles;
  const int mycount = (int)ctx.deps.size() - 1;
  ctx.myoffset = 1;
  if(r==0){
    std::vector<int> counts(ntiles); counts[0]=mycount;
    for(int t=1;t<ntiles;t++) c::CommRecv(counts[t], t, TAG_COUNT);
    dh_label_t off = 1;
    for(int t=0;t<ntiles;t++){                                  // prefix sum in tile order
      const dh_label_t this_off = off; off += counts[t];
      if(t==0) ctx.myoffset = this_off; else c::CommSend(this_off, t, TAG_OFFSET);
    }
    n_global_r0 = off;                                          // 1 + total depressions across tiles
  } else {
    c::CommSend(mycount, 0, TAG_COUNT);
    c::CommRecv(ctx.myoffset, 0, TAG_OFFSET);
  }
}

// Stage 4: map this rank's local labels into the global namespace (its own slice; no gather).
static void build_global_labels(RankCtx &ctx){
  const int w=ctx.w, H=ctx.H;
  ctx.glab = rd::Array2D<dh_label_t>(w, H);
  for(int y=0;y<H;y++) for(int x=0;x<w;x++) ctx.glab(x,y) = gmap(ctx.label(x,y), ctx.myoffset);
}

// Stage 5: distributed conduit resolution (eng-doc section 2, v1 gather-and-resolve). Resolve every
// BOUNDARY cell to the real depression/ocean it drains into and overlay the result onto ctx.glab_pc.
static void resolve_conduits(RankCtx &ctx){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, H=ctx.H, ntiles=ctx.ntiles;
  // PHASE 1 (LOCAL): walk each BOUNDARY cell along this tile's own fd to a local terminal
  // (a global label) or, at a NO_FLOW seam seed, hand off across the seam (drain_local uses
  // the halo). Emits one O(boundary) LWRec per BOUNDARY cell. Also publish this tile's
  // edge-column global labels so rank 0 can read an EXIT target's label. Nothing but these
  // O(boundary) records leaves the rank.
  std::vector<LWRec>  mylw;
  std::vector<CellLab> myedge;
  const auto localwalk = [&](int gx,int gy)->LWRec{
    int cx=gx, cy=gy;
    for(unsigned guard=0; guard<=ctx.label.size(); guard++){
      const dh_label_t ll = ctx.label(cx-x0,cy);
      if(ll!=BOUNDARY) return { gx,gy, 1, gmap(ll,ctx.myoffset), 0,0 };   // local terminal
      const int8_t f = ctx.fd(cx-x0,cy);
      if(f!=rd::NO_FLOW){ cx+=rd::d8x[f]; cy+=rd::d8y[f]; }           // stays in this tile
      else { int nx,ny; bool toO;                                    // seam seed: cross the strip
        if(!ctx.drain_local(cx,cy,nx,ny,toO) || toO) return { gx,gy, 1, OCEAN, 0,0 };
        return { gx,gy, 0, 0, nx,ny }; }                             // EXIT to neighbour cell
    }
    return { gx,gy, 1, OCEAN, 0,0 };
  };
  for(int y=0;y<H;y++)                                               // ALL BOUNDARY cells: the label
    for(int gx=x0;gx<x1;gx++)                                        // spreads inward through FloodAndAssignDepressions,
      if(ctx.label(gx-x0,y)==BOUNDARY) mylw.push_back(localwalk(gx,y));  // not just the seeded seam cells
  for(int gc : ctx.seam_cols)                                       // edge-column labels (EXIT targets
    for(int y=0;y<H;y++) myedge.push_back({ gc, y, ctx.glab(gc-x0,y) }); // land on a neighbour's edge column)

  // PHASE 2 (rank 0): gather the O(boundary) records, chase each BOUNDARY cell to its
  // terminal, scatter the resolved labels back to their owning rank.
  std::vector<CellLab> myresolved;
  if(r==0){
    std::map<std::pair<int,int>,LWRec>     lwmap;
    std::map<std::pair<int,int>,dh_label_t> edgemap;
    const auto absorb = [&](const std::vector<LWRec> &lw, const std::vector<CellLab> &ed){
      for(const auto &q : lw) lwmap[{q.gx,q.gy}] = q;
      for(const auto &e : ed) edgemap[{e.gx,e.gy}] = e.label;
    };
    absorb(mylw, myedge);
    for(int t=1;t<ntiles;t++){
      std::vector<LWRec> lw; std::vector<CellLab> ed;
      c::CommRecv(lw, t, TAG_LW); c::CommRecv(ed, t, TAG_EDGE);
      absorb(lw, ed);
    }
    const auto chase = [&](int gx,int gy)->dh_label_t{
      int cx=gx, cy=gy;
      for(unsigned guard=0; guard<=lwmap.size()+1; guard++){
        const LWRec &q = lwmap.at({cx,cy});
        if(q.terminal) return q.label;
        const auto it = edgemap.find({q.ex,q.ey});                  // EXIT target's global label
        const dh_label_t nl = (it==edgemap.end()) ? OCEAN : it->second;
        if(nl!=BOUNDARY) return nl;                                 // terminal across the seam
        cx=q.ex; cy=q.ey;                                           // else chain on its LWRec
      }
      return OCEAN;
    };
    std::vector<std::vector<CellLab>> out(ntiles);                  // resolved labels per owning rank
    for(const auto &kv : lwmap){
      const int gx=kv.first.first, gy=kv.first.second;
      out[ctx.tile_of(gx)].push_back({ gx, gy, chase(gx,gy) });
    }
    for(int t=1;t<ntiles;t++) c::CommSend(out[t], t, TAG_RESOLVED);
    myresolved = std::move(out[0]);
  } else {
    c::CommSend(mylw,   0, TAG_LW);
    c::CommSend(myedge, 0, TAG_EDGE);
    c::CommRecv(myresolved, 0, TAG_RESOLVED);
  }

  // Overlay the resolved BOUNDARY labels onto this rank's global-label slice.
  ctx.glab_pc = ctx.glab;
  for(const auto &c2 : myresolved) ctx.glab_pc(c2.gx-x0, c2.gy) = c2.label;
}

// Stage 6: FLAT-LABEL RECONCILIATION (ENH-8; called only under DH_FLAT_PARTITION_REPLAY).
// The per-tile flood labels a seam-straddling flat's cells inconsistently across the seam; reconcile
// glab_pc to serial's EXACT partition (the pit-index flood replay) so the outlet scan + ConstructHierarchyAndVolumes build
// serial's tree, not just a volume-correct one. Fully per-rank: each rank replays the partition over an
// ADAPTIVE halo it fetches from neighbours by a chained (systolic) column exchange -- a band advances one
// tile per round, so a halo wider than one tile is relayed THROUGH the intervening ranks. Grow until the
// OWNED pit-labels are stable for TWO consecutive rounds (one is a coincidence on a wide flat) OR the halo
// cap. Then map each owned cell to serial's partition using the stitch's proven canonicalisation (survivor
// = min global leaf label among leaves whose pit lies in the basin + a true-pit stamp) and reduce the
// O(#deps) survivor map to rank 0. No rank reads a foreign tile interior -> footprint O(N/P)+O(cap*bnd).
// Consumes n_global_r0 (rank 0); writes ctx.glab_pc + ctx.fl_relabel/fl_ndense/fl_pitstamp.
static void reconcile_flats(RankCtx &ctx, dh_label_t n_global_r0){
  // Local bindings so the algorithm body reads exactly as it did inside rank_main.
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, w=ctx.w, H=ctx.H, W=ctx.W, ntiles=ctx.ntiles;
  const float ocean_level=ctx.ocean_level; const int halo_cap=ctx.halo_cap;
  auto& dem=ctx.dem; auto& glab_pc=ctx.glab_pc; auto& deps=ctx.deps;
  const dh_label_t myoffset=ctx.myoffset;
  auto& fl_relabel=ctx.fl_relabel; auto& fl_ndense=ctx.fl_ndense; auto& fl_pitstamp=ctx.fl_pitstamp;
  const auto tile_of=[&](int x){ return ctx.tile_of(x); };
      const int cap = std::min(halo_cap, W);          // cap columns per side; default (INT_MAX)->W = adaptive/unbounded
      rd::Array2D<dh_label_t> gc_owned(w,H,OCEAN);   // survivor label per owned cell

      // Per-column store keyed by GLOBAL column: owned columns seeded; halo columns appended as relays arrive.
      std::map<int,std::vector<float>>      colE;      // elevation
      std::map<int,std::vector<uint8_t>>    colO;      // ocean flag
      std::map<int,std::vector<dh_label_t>> colG;      // pre-reconciliation glab_pc
      for(int gx=x0;gx<x1;gx++){ std::vector<float> e(H); std::vector<uint8_t> o(H); std::vector<dh_label_t> g(H);
        const int lx=gx-x0; for(int y=0;y<H;y++){ e[y]=dem(lx,y); o[y]=(dem.isNoData(lx,y)||dem(lx,y)==ocean_level); g[y]=glab_pc(lx,y); }
        colE[gx]=std::move(e); colO[gx]=std::move(o); colG[gx]=std::move(g); }

      const auto pack=[&](int g0,int g1)->Band{ Band b; b.g0=g0; b.n=g1-g0; b.e.resize((size_t)b.n*H); b.o.resize((size_t)b.n*H); b.g.resize((size_t)b.n*H);
        for(int gx=g0;gx<g1;gx++){ const auto&e=colE.at(gx); const auto&o=colO.at(gx); const auto&g=colG.at(gx);
          for(int y=0;y<H;y++){ const size_t i=(size_t)(gx-g0)*H+y; b.e[i]=e[y]; b.o[i]=o[y]; b.g[i]=g[y]; } } return b; };
      const auto absorb=[&](const Band&b){ for(int c2=0;c2<b.n;c2++){ const int gx=b.g0+c2;
          if(gx<x0-cap || gx>=x1+cap || gx<0 || gx>=W || colE.count(gx)) continue;   // cap + grid bounds; skip dups
          std::vector<float> e(H); std::vector<uint8_t> o(H); std::vector<dh_label_t> g(H);
          for(int y=0;y<H;y++){ e[y]=b.e[(size_t)c2*H+y]; o[y]=b.o[(size_t)c2*H+y]; g[y]=b.g[(size_t)c2*H+y]; }
          colE[gx]=std::move(e); colO[gx]=std::move(o); colG[gx]=std::move(g); } };

      // Windowed pit-index replay over the columns currently held ([Lw,Rw)). Label = basin PIT's GLOBAL cell
      // index (namespace-free, consistent across tiles). Dense result over the window.
      const auto replay=[&](int Lw,int Rw)->std::vector<dh_label_t>{
        const int ww=Rw-Lw; std::vector<dh_label_t> Pv((size_t)ww*H, dh::NO_DEP);
        const auto lidx=[&](int gx,int y){ return (size_t)(gx-Lw)*H+y; };
        const auto inwin=[&](int gx){ return gx>=Lw&&gx<Rw; };
        const auto isoc=[&](int gx,int y){ return colO.at(gx)[y]!=0; };
        const auto elev=[&](int gx,int y){ return colE.at(gx)[y]; };
        std::map<float,std::vector<long>> bk;
        const auto push=[&](int gx,int y){ bk[elev(gx,y)].push_back((long)y*W+gx); };
        for(int y=0;y<H;y++) for(int gx=Lw;gx<Rw;gx++){
          if(isoc(gx,y)){ Pv[lidx(gx,y)]=OCEAN; push(gx,y); continue; }
          const float e=elev(gx,y); bool lower=false;
          for(int dy=-1;dy<=1&&!lower;dy++) for(int dx=-1;dx<=1;dx++){ if(!dx&&!dy)continue; int nx=gx+dx,ny=y+dy;
            if(inwin(nx)&&ny>=0&&ny<H&&elev(nx,ny)<e){ lower=true; break; } }
          if(!lower) push(gx,y);
        }
        while(!bk.empty()){ auto it=bk.begin(); const float e=it->first; std::vector<long> cur=std::move(it->second); bk.erase(it);
          std::sort(cur.begin(),cur.end());
          while(!cur.empty()){ const long ci=cur.back(); cur.pop_back(); const int cx=ci%W,cy=ci/W;
            dh_label_t cl=Pv[lidx(cx,cy)]; if(cl==dh::NO_DEP){ cl=(dh_label_t)ci; Pv[lidx(cx,cy)]=cl; }
            for(int dy=-1;dy<=1;dy++) for(int dx=-1;dx<=1;dx++){ if(!dx&&!dy)continue; int nx=cx+dx,ny=cy+dy;
              if(!inwin(nx)||ny<0||ny>=H) continue; if(Pv[lidx(nx,ny)]!=dh::NO_DEP) continue;
              Pv[lidx(nx,ny)]=cl; if(elev(nx,ny)==e) cur.push_back((long)ny*W+nx); else bk[elev(nx,ny)].push_back((long)ny*W+nx); } } }
        return Pv;
      };

      // Chained (systolic) halo growth + 2-stable convergence. fwdR = band relayed to r+1 (grows its LEFT
      // halo); fwdL = band relayed to r-1 (grows its RIGHT halo). Init = my owned columns. All ranks loop in
      // lockstep (a converged rank keeps relaying for others) until the OR-reduce says no rank wants more.
      Band fwdR=pack(x0,x1), fwdL=pack(x0,x1);
      std::vector<dh_label_t> finalPv; int finalLw=x0; std::vector<dh_label_t> prevOwned; int stable=0;
      FlatComm hc{r, ntiles, r>0, r<ntiles-1, TAG_HALO_L, TAG_HALO_R, TAG_HALO_CHG, TAG_HALO_CONT};
      for(int round=0; ; round++){
        const int Lw=colE.begin()->first, Rw=colE.rbegin()->first+1;
        finalPv=replay(Lw,Rw); finalLw=Lw;
        std::vector<dh_label_t> ow((size_t)w*H);
        for(int y=0;y<H;y++) for(int gx=x0;gx<x1;gx++) ow[(size_t)(gx-x0)*H+y]=finalPv[(size_t)(gx-Lw)*H+y];
        stable = (round>0 && ow==prevOwned) ? stable+1 : 0;
        prevOwned=std::move(ow);
        const bool atLeft  = (Lw==0) || (x0-Lw>=cap);
        const bool atRight = (Rw==W) || (Rw-x1>=cap);
        const bool want = (stable<2) && !(atLeft&&atRight);
        if(!hc.any(want)) break;                       // stop only when NO rank wants more (all 2-stable or capped)
        if(r+1<ntiles) c::CommSend(fwdR, r+1, TAG_HALO_L);   // relay -> r+1 grows its LEFT halo
        if(r-1>=0)     c::CommSend(fwdL, r-1, TAG_HALO_R);   // relay -> r-1 grows its RIGHT halo
        Band inL,inR;
        if(r-1>=0)     { c::CommRecv(inL, r-1, TAG_HALO_L); absorb(inL); fwdR=std::move(inL); }  // from left; forward it further right next round
        if(r+1<ntiles) { c::CommRecv(inR, r+1, TAG_HALO_R); absorb(inR); fwdL=std::move(inR); }  // from right; forward further left
      }

      if(std::getenv("DH_HALO_DIAG")){                 // footprint/exercise diagnostic (gated)
        const int Lw=colE.begin()->first, Rwd=colE.rbegin()->first+1;
        // Build the whole line then write it once: ranks share stdout, and a single write interleaves
        // far less than a chain of <<. On stdout (not stderr) so `2>/dev/null` drops richdem progress bars.
        std::ostringstream os;
        os<<"HALO-DIAG rank="<<r<<" owned=["<<x0<<","<<x1<<") halo=["<<Lw<<","<<Rwd<<")"
          <<" left_tiles="<<(tile_of(std::max(0,Lw))!=r?(r-tile_of(std::max(0,Lw))):0)
          <<" right_tiles="<<(Rwd>x1?(tile_of(Rwd-1)-r):0)
          <<" owned_cols="<<(x1-x0)<<" held_cols="<<(int)colE.size()<<" W="<<W<<"\n";
        std::cout<<os.str()<<std::flush;
      }
      // ---- Stitch-style canonicalisation (dephier_stitch.cpp DH_FLAT_PARTITION_REPLAY, proven 107/107) ----
      // A replay basin is identified by rb = its PIT's GLOBAL cell index (pit-index labelling). Its SURVIVOR is
      // the MIN global leaf label among leaves whose pit lies in it; every cell of the basin takes that label,
      // and the survivor leaf is stamped with the true pit (rb). This is exactly rb2leaf + the pit-stamp the
      // stitch uses -- more robust than v1's `glab(pit)` on tilings where the tile-local pit != the global pit.
      // STEP A: each rank emits (rb at its OWN leaves' pits, that leaf's global label). rb of a leaf pit is an
      // owned cell -> read from finalPv. A leaf whose pit drains to sea (rb==OCEAN) is dropped (not emitted).
      RbLeaf myrl;
      for(dh_label_t k=1;k<deps.size();k++){
        if(deps[k].pit_cell==dh::NO_VALUE) continue;
        int plx,ply; dem.iToxy(deps[k].pit_cell, plx, ply); const int pgx=x0+plx;
        if(pgx<finalLw || pgx>=colE.rbegin()->first+1) continue;                   // pit outside window (cap): skip
        const dh_label_t rbv = finalPv[(size_t)(pgx-finalLw)*H+ply];
        if(rbv==OCEAN || (long)rbv>=(long)W*H) continue;
        myrl.rb.push_back((int64_t)rbv); myrl.leaf.push_back(gmap(k,myoffset));
      }
      // STEP B: rank 0 gathers, picks survivor = min leaf per rb + its true-pit stamp, broadcasts the surv map.
      RbLeaf surv;                                                                  // rb[] -> leaf[] (survivor per basin)
      if(r==0){
        std::map<int64_t,dh_label_t> best;
        const auto take=[&](const RbLeaf&v){ for(size_t i=0;i<v.rb.size();i++){ auto it=best.find(v.rb[i]);
          if(it==best.end()||v.leaf[i]<it->second) best[v.rb[i]]=v.leaf[i]; } };
        take(myrl);
        for(int t=1;t<ntiles;t++){ RbLeaf v; c::CommRecv(v,t,TAG_REP); take(v); }
        for(const auto&pr:best){ surv.rb.push_back(pr.first); surv.leaf.push_back(pr.second);
                                 fl_pitstamp[pr.second]=pr.first; }                 // survivor leaf -> its true pit cell
        for(int t=1;t<ntiles;t++) c::CommSend(surv, t, TAG_REP);
      } else { c::CommSend(myrl, 0, TAG_REP); c::CommRecv(surv, 0, TAG_REP); }
      std::map<int64_t,dh_label_t> survmap; for(size_t i=0;i<surv.rb.size();i++) survmap[surv.rb[i]]=surv.leaf[i];

      // STEP C: Gc(cell) = survivor of its replay basin (rb); sea-drain -> OCEAN; a basin with no leaf (cap
      // fallback) keeps the cell's own label so nothing is lost. Collect the distinct USED labels for compaction.
      std::set<dh_label_t> used_local;
      for(int y=0;y<H;y++) for(int lx=0;lx<w;lx++){
        const int gx=x0+lx;
        if(colO.at(gx)[y]){ gc_owned(lx,y)=OCEAN; continue; }
        const dh_label_t Pl=finalPv[(size_t)(gx-finalLw)*H+y];
        dh_label_t s;
        if(Pl==OCEAN || (long)Pl>=(long)W*H) s=OCEAN;
        else { auto it=survmap.find((int64_t)Pl); s = (it!=survmap.end()) ? it->second : glab_pc(lx,y); }
        gc_owned(lx,y)=s;
        if(s!=OCEAN) used_local.insert(s);
      }
      // STEP D: OR the used-label sets to rank 0; dense-renumber survivors; broadcast the densify map.
      std::vector<dh_label_t> usedvec(used_local.begin(),used_local.end());
      std::vector<dh_label_t> fl_full;                                              // old label -> dense survivor id (or NO_VALUE)
      if(r==0){
        std::vector<char> used(n_global_r0,0); used[0]=1;
        const auto take=[&](const std::vector<dh_label_t>&v){ for(dh_label_t L:v) if(L<n_global_r0) used[L]=1; };
        take(usedvec);
        for(int t=1;t<ntiles;t++){ std::vector<dh_label_t> v; c::CommRecv(v,t,TAG_FLREL); take(v); }
        std::vector<dh_label_t> dense(n_global_r0, dh::NO_VALUE); dh_label_t nd=0;
        for(dh_label_t L=0;L<n_global_r0;L++) if(used[L]) dense[L]=nd++;
        fl_ndense=nd;
        fl_full.assign(n_global_r0, dh::NO_VALUE); for(dh_label_t L=0;L<n_global_r0;L++) if(used[L]) fl_full[L]=dense[L];
        fl_relabel = fl_full;                                                       // place() keeps used leaves (NO_VALUE dropped)
        for(int t=1;t<ntiles;t++) c::CommSend(fl_full, t, TAG_FLREL);
      } else { c::CommSend(usedvec, 0, TAG_FLREL); c::CommRecv(fl_full, 0, TAG_FLREL); }
      // STEP E: densify owned glab_pc into the survivor namespace.
      for(int y=0;y<H;y++) for(int lx=0;lx<w;lx++){
        const dh_label_t s=gc_owned(lx,y);
        glab_pc(lx,y) = (s==OCEAN) ? OCEAN : fl_full[s];
      }
}

// Stage 7: distributed outlet set (eng-doc component 4). Build this tile's intra-tile outlet DB and
// its RIGHT-seam edge DB (via the shared dh_outlets scan), then gather to rank 0 and merge all intra
// then all edge in rank order (matching the stitch's outlet order) into outlet_db_dist.
static void build_outlets(RankCtx &ctx, std::map<OutKey,OutVal> &outlet_db_dist){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, W=ctx.W, H=ctx.H, ntiles=ctx.ntiles;
  auto& dem=ctx.dem; auto& glab_pc=ctx.glab_pc; const auto& bounds=ctx.bounds;
    c::CommBarrier();                                            // separate the conduit gather from this one
    // Where a cell's water runs on to, over own columns; the halos supply the neighbours across a seam.
    const auto onward_own = [&](int x,int y){ return OnwardElev(x,y,W,H, [&](int a,int b){ return ctx.elev(a,b); },
                                                                     [&](int a,int b){ return ctx.is_ocean(a,b); }); };
    // Intra-tile outlet DB via the shared scan (dh_outlets.hpp, ENH-5): adjacencies whose neighbour is in
    // THIS tile (own columns only). Accessors take GLOBAL (x,y) and map to this tile's local arrays.
    OutletDB<int64_t> myintra;
    {
      const auto label  = [&](int x,int y){ return glab_pc(x-x0,y); };
      const auto elev   = [&](int x,int y){ return dem(x-x0,y); };
      const auto cidx   = [&](int x,int y){ return (int64_t)y*W+x; };
      const auto nodata = [&](int x,int y){ return dem.isNoData(x-x0,y); };
      OutletScanIntra(myintra, x0, x1, W, H, label, elev, cidx, nodata, onward_own,
                        [&](int /*x*/,int nx){ return nx>=x0 && nx<x1; });  // same tile == own columns
    }
    // HandleEdge across seams: send my LEFT edge column (resolved) to r-1; each rank runs the
    // match for its RIGHT seam using the neighbour's LEFT-edge strip. O(H) per seam.
    if(r>0){
      ResStrip s; s.label.resize(H); s.elev.resize(H); s.nodata.resize(H); s.onward.resize(H);
      for(int y=0;y<H;y++){ s.label[y]=glab_pc(0,y); s.elev[y]=dem(0,y); s.nodata[y]=dem.isNoData(0,y); s.onward[y]=onward_own(x0,y); }
      c::CommSend(s, r-1, TAG_RES_LEFT);
    }
    OutletDB<int64_t> myedgedb;
    if(r<ntiles-1){
      ResStrip nbr; c::CommRecv(nbr, r+1, TAG_RES_LEFT);
      const int cA=x1-1, cB=bounds[r+1];                        // own right edge / neighbour left edge (x1)
      // Side A = my own right-edge column (local arrays); side B = the neighbour's exchanged LEFT-edge strip.
      OutletScanSeam(myedgedb, H,
        [&](int y){return glab_pc(cA-x0,y);},[&](int y){return dem(cA-x0,y);},[&](int y){return (int64_t)y*W+cA;},[&](int y){return dem.isNoData(cA-x0,y);},[&](int y){return onward_own(cA,y);},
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

// Stage 8: gather depression records to rank 0 (eng-doc component 7) and assemble the leaf hierarchy.
// Each rank ships its leaf depressions with dep_label/pit_cell remapped to global; rank 0 places them
// into Gdist (under flat_replay, remapped to dense survivor ids with emptied leaves dropped and the
// survivor stamped with the basin's true pit).
static void gather_and_assemble(RankCtx &ctx, bool flat_replay, dh_label_t n_global_r0,
                                dh::DepressionHierarchy<float> &Gdist){
  const int r=ctx.r, x0=ctx.x0, W=ctx.W, ntiles=ctx.ntiles;
  auto& dem=ctx.dem; auto& deps=ctx.deps; const dh_label_t myoffset=ctx.myoffset;
  const auto& full=ctx.full;
  auto& fl_relabel=ctx.fl_relabel; auto& fl_ndense=ctx.fl_ndense; auto& fl_pitstamp=ctx.fl_pitstamp;
    std::vector<dh::Depression<float>> myrecs;
    for(dh_label_t k=1;k<deps.size();k++){
      auto d = deps[k];
      d.dep_label = gmap(k, myoffset);
      if(d.pit_cell != dh::NO_VALUE){
        int lx,ly; dem.iToxy(d.pit_cell, lx, ly);
        d.pit_cell = (dh::flat_c_idx)ly*W + (x0+lx);              // tile-local -> global row-major index
      }
      myrecs.push_back(d);
    }
    if(r==0){
      Gdist = dh::DepressionHierarchy<float>(flat_replay ? fl_ndense : n_global_r0);
      Gdist[0] = deps[0]; Gdist[0].dep_label = 0;                 // the shared ocean node
      // Under flat_replay, remap each leaf's label to its dense survivor id and DROP emptied leaves (a
      // straddling basin's non-surviving half); the survivor record (pit_cell == the basin's true pit) is kept.
      const auto place=[&](const std::vector<dh::Depression<float>> &v){ for(const auto &d:v){
        dh_label_t nl = flat_replay ? fl_relabel[d.dep_label] : d.dep_label;
        if(nl==dh::NO_VALUE) continue;                            // emptied leaf: dropped
        auto dd=d; dd.dep_label=nl;
        if(flat_replay){ auto it=fl_pitstamp.find(d.dep_label);   // stamp survivor with the basin's TRUE pit
          if(it!=fl_pitstamp.end()){ const int64_t rb=it->second; int px,py; full.iToxy(rb,px,py);
            dd.pit_cell=(dh::flat_c_idx)rb; dd.pit_elev=full(px,py); } }
        Gdist[nl]=dd; } };
      place(myrecs);
      for(int t=1;t<ntiles;t++){ std::vector<dh::Depression<float>> v; c::CommRecv(v,t,TAG_DEPREC); place(v); }
    } else {
      c::CommSend(myrecs, 0, TAG_DEPREC);
    }
}

// Stage 9: Phase C (rank 0, grid-free assembly) + distributed Phase D (marginal volumes). Rank 0
// assembles the hierarchy from the gathered records + distributed outlet set, then broadcasts the
// light tree (out_elev + parent per node). Each rank computes the marginal (cell_count,
// total_elevation) contribution of ITS OWN cells -- the exact per-cell walk-up of
// CalculateMarginalVolumes, but tile-local -- and the O(#deps) partials reduce to rank 0, which
// applies them and runs the grid-free CalculateTotalVolumes. No rank but the owner reads any cell,
// so the last full-grid dependency (Phase D) is now distributed.
static void construct_hierarchy_and_volumes(RankCtx &ctx, std::map<OutKey,OutVal> &outlet_db_dist,
                                            dh::DepressionHierarchy<float> &Gdist){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, H=ctx.H, ntiles=ctx.ntiles;
  auto& dem=ctx.dem; auto& glab_pc=ctx.glab_pc;
    c::CommBarrier();
    std::vector<float>      tree_out_elev;
    std::vector<dh_label_t> tree_parent;
    if(r==0){
      std::vector<dh::Outlet<float>> outlets;
      for(const auto &kv : outlet_db_dist)
        outlets.emplace_back(kv.first.first, kv.first.second,
          dh::Sill<float,dh::flat_c_idx>{kv.second.out_elev, kv.second.beyond_elev, (dh::flat_c_idx)kv.second.out_cell});
      dh::ConstructHierarchy<float>(Gdist, outlets);   // grid-free; grows Gdist with meta nodes
      const dh_label_t T = Gdist.size();
      tree_out_elev.resize(T); tree_parent.resize(T);
      for(dh_label_t i=0;i<T;i++){ tree_out_elev[i]=Gdist[i].out_elev; tree_parent[i]=Gdist[i].parent; }
      for(int t=1;t<ntiles;t++){ c::CommSend(tree_out_elev,t,TAG_TREE_E); c::CommSend(tree_parent,t,TAG_TREE_P); }
    } else {
      c::CommRecv(tree_out_elev, 0, TAG_TREE_E);
      c::CommRecv(tree_parent,   0, TAG_TREE_P);
    }
    const dh_label_t T = tree_out_elev.size();
    std::vector<uint32_t> dcount(T, 0);
    std::vector<double>   delev (T, 0.0);
    for(int y=0;y<H;y++) for(int gx=x0;gx<x1;gx++){             // this rank's own cells only
      if(dem.isNoData(gx-x0,y)) continue;
      const float me = dem(gx-x0,y);
      dh_label_t cl = glab_pc(gx-x0,y);
      while(cl!=OCEAN && me > tree_out_elev[cl]) cl = tree_parent[cl];   // walk up to the depression it belongs to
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

// Stage 10: per-cell flowdir seam fix-up (eng-doc section 6, non-flat crossings) + ENH-1 flats.
// A tile flood cannot point a cell across its own boundary, so a cell whose true drainage exits the
// tile is left NO_FLOW (a land seam seed) or points at the wrong ocean cell. Every other cell already
// matches serial. Restore serial's choice using ONLY the 1-column halo: a land seam seed points to
// its lowest cross-tile neighbour at/below its pit (highest-index tie); a sea-draining cell points to
// its highest-index adjacent ocean cell. Then resolve THIS tile's flats per-rank (bit-identical to
// serial) via three monotone relaxations with a per-round seam exchange + convergence all-reduce.
static void fix_flowdirs(RankCtx &ctx){
  const int r=ctx.r, x0=ctx.x0, x1=ctx.x1, w=ctx.w, H=ctx.H, W=ctx.W, ntiles=ctx.ntiles;
  auto& dem=ctx.dem; auto& fd=ctx.fd; auto& label=ctx.label; auto& gfix=ctx.gfix;
  auto& haloL=ctx.haloL; auto& haloR=ctx.haloR;
  const auto elev     = [&](int gx,int y){ return ctx.elev(gx,y); };
  const auto is_ocean = [&](int gx,int y){ return ctx.is_ocean(gx,y); };
    const auto isnodata=[&](int gx,int y)->bool{
      if(gx>=x0 && gx<x1) return dem.isNoData(gx-x0,y);
      if(gx==x0-1)        return haloL.nodata[y];
      return haloR.nodata[y];
    };
    const auto gidx=[&](int gx,int y)->int64_t{ return (int64_t)y*W+gx; };
    const auto dir_to=[&](int dx,int dy)->int8_t{ for(int n=1;n<=8;n++) if(rd::d8x[n]==dx && rd::d8y[n]==dy) return (int8_t)n; return rd::NO_FLOW; };
    gfix = fd;                                                   // start from the tile's flood flowdirs (ctx-aliased)
    for(int y=0;y<H;y++) for(int lx=0;lx<w;lx++){
      const int gx=x0+lx;
      if(fd(lx,y)==rd::NO_FLOW && !dem.isNoData(lx,y) && label(lx,y)!=OCEAN){
        const float fe=dem(lx,y); const int64_t fi=gidx(gx,y);
        int bnx=0,bny=0; int64_t bi=-1; float be=std::numeric_limits<float>::infinity();
        for(int dy=-1;dy<=1;dy++) for(int dx=-1;dx<=1;dx++){
          if(!dx && !dy) continue;
          const int nx=gx+dx, ny=y+dy;
          if(nx<0||nx>=W||ny<0||ny>=H || isnodata(nx,ny)) continue;
          if(!(nx<x0 || nx>=x1)) continue;                       // cross-seam neighbours only
          const float e=elev(nx,ny); if(e>fe) continue;          // at or below the pit
          const int64_t idx=gidx(nx,ny);
          if(e<be || (e==be && idx>bi)){ be=e; bi=idx; bnx=nx; bny=ny; }
        }
        if(bi>=0 && (be<fe || bi>fi)) gfix(lx,y)=dir_to(bnx-gx, bny-y);
      } else if(label(lx,y)==OCEAN && !dem.isNoData(lx,y)){       // sea-draining cell
        int64_t bi=-1; int bnx=0,bny=0;
        for(int dy=-1;dy<=1;dy++) for(int dx=-1;dx<=1;dx++){
          if(!dx && !dy) continue;
          const int nx=gx+dx, ny=y+dy;
          if(nx<0||nx>=W||ny<0||ny>=H || !is_ocean(nx,ny)) continue;
          const int64_t idx=gidx(nx,ny);
          if(idx>bi){ bi=idx; bnx=nx; bny=ny; }
        }
        if(bi>=0 && (bnx<x0 || bnx>=x1)) gfix(lx,y)=dir_to(bnx-gx, bny-y);
      }
    }

    // ENH-1: resolve THIS tile's flats per-rank (bit-identical to serial), holding only the tile + a
    // 1-column halo -- three monotone relaxations with a per-round seam exchange + convergence all-reduce.
    { FlatComm fc{r, ntiles, r>0, r<ntiles-1, TAG_FLAT_L, TAG_FLAT_R, TAG_FLAT_CHG, TAG_FLAT_CONT};
      ResolveFlatFlowdirsRelaxedPerRank(dem, gfix, fc); }
}

// Stage 11: ship this rank's results into its dist[] slot (ranks write disjoint slots) and barrier.
static void ship_for_verify(RankCtx &ctx, std::vector<Result> &dist){
  const int r=ctx.r;
    dist[r].label = std::move(ctx.label);                        // ranks write disjoint slots
    dist[r].gfix  = std::move(ctx.gfix);
    dist[r].fd    = std::move(ctx.fd);
    dist[r].glab  = std::move(ctx.glab);
    dist[r].glab_pc = std::move(ctx.glab_pc);
    dist[r].nboundary = ctx.nboundary;
    dist[r].ndep  = (int)ctx.deps.size() - 1;
    dist[r].offset= ctx.myoffset;
    c::CommBarrier();
}

static void print_usage(const char *prog){
  std::cout <<
    "Usage: "<<prog<<" <Input DEM> <Ocean Level> <Split Cols> [Flat Halo Cap]\n"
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
    "  [Flat Halo Cap]  Optional. Max halo columns per side for the per-tile flat\n"
    "                   resolution. Default: unbounded = bit-identical to serial. A\n"
    "                   finite cap bounds the footprint to O(cap*boundary) but may not\n"
    "                   be serial-identical inside flats wider than the cap (still a\n"
    "                   valid flow field and tree).\n"
    "\n"
    "Modes (environment variables; set to any value to enable):\n"
    "  DH_FLAT_PARTITION_REPLAY  Reproduce serial's EXACT flat-label partition across\n"
    "                            seams, so the tree is bit-identical to serial (not\n"
    "                            just volume-correct). Default off.\n"
    "  DH_HALO_DIAG              Print each rank's flat-replay halo footprint.\n"
    "\n"
    "See BENCHMARKS.md (\"Choosing a mode\") for the footprint-vs-exactness trade-off among the default\n"
    "(no replay), uncapped replay, and capped replay modes, and how to pick a halo cap.\n";
}

int main(int argc, char **argv){
  if(argc>=2){ const std::string a1=argv[1]; if(a1=="-h" || a1=="--help"){ print_usage(argv[0]); return 0; } }
  commt::CommStartup();                      // process lifecycle (MPI_Init; no-op for the shim). Must
                                             // precede any CommRank/Size. Matched CommShutdown at the ends.
  if(argc!=4 && argc!=5){
    print_usage(argv[0]);
    commt::CommShutdown();
    return -1;
  }
  const std::string in_name     = argv[1];
  const float       ocean_level = std::stod(argv[2]);
  const int         halo_cap    = (argc==5) ? std::stoi(argv[4]) : std::numeric_limits<int>::max();

  rd::Array2D<float> full(in_name);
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

  const auto tile_of = [&](int x){ int t=0; while(t+1<(int)bounds.size() && x>=bounds[t+1]) t++; return t; };
  const auto is_ocean_full = [&](int x,int y){ return full.isNoData(x,y) || full(x,y)==ocean_level; };

  // ---- ORACLE: per-tile FloodAndAssignDepressions with BOUNDARY from the FULL grid (dephier_stitch's step) ----
  // Lowest strictly-downhill land neighbour on the full grid; ties by highest cell index
  // (radix pop order). Identical to the stitch's drain().
  const auto drain_full = [&](int x,int y,int &lx,int &ly,bool &to_ocean)->bool{
    const float focal = full(x,y);
    float best = std::numeric_limits<float>::infinity(); bool found=false; to_ocean=false;
    for(int dy=-1;dy<=1;dy++) for(int dx=-1;dx<=1;dx++){
      if(!dx && !dy) continue;
      int nx=x+dx, ny=y+dy;
      if(!full.inGrid(nx,ny)) continue;
      if(is_ocean_full(nx,ny)){ to_ocean=true; continue; }
      const float e = full(nx,ny);
      if(e >= focal) continue;
      if(e <= best){ best=e; lx=nx; ly=ny; found=true; }
    }
    return found;
  };

  std::vector<Result> oracle(ntiles), dist(ntiles);

  for(int t=0;t<ntiles;t++){
    const int x0=bounds[t], x1=bounds[t+1];
    rd::Array2D<float>     dem   = extract_cols(full, x0, x1);
    rd::Array2D<dh_label_t> label = ocean_labels(dem, ocean_level);
    std::vector<int> seam_cols;
    if(t>0)        seam_cols.push_back(x0);
    if(t<ntiles-1) seam_cols.push_back(x1-1);
    int nb=0;
    for(int gc : seam_cols)
      for(int y=0;y<H;y++){
        const int lc = gc - x0;
        if(label(lc,y)!=NO_DEP) continue;
        int lx,ly; bool to_ocean;
        if(drain_full(gc,y,lx,ly,to_ocean) && !to_ocean && tile_of(lx)!=t){ label(lc,y)=BOUNDARY; nb++; }
      }
    rd::Array2D<int8_t> fd(dem.width(), dem.height(), rd::NO_FLOW);
    dh::DepressionHierarchy<float> deps; std::vector<dh::Outlet<float>> outlets;
    dh::FloodAndAssignDepressions<float,rd::Topology::D8>(dem, label, fd, deps, outlets, /*permit_without_baselevel_seed=*/true);
    oracle[t].label = std::move(label);
    oracle[t].fd    = std::move(fd);
    oracle[t].nboundary = nb;
    oracle[t].ndep  = (int)deps.size() - 1;
  }
  // Oracle namespace remap: prefix-sum the per-tile depression counts (the stitch's next_offset
  // accumulation), then map each tile's local labels into the global grid (BOUNDARY unresolved).
  rd::Array2D<dh_label_t> gLabel_oracle(W, H, OCEAN);
  {
    dh_label_t next = 1;
    for(int t=0;t<ntiles;t++){ oracle[t].offset = next; next += oracle[t].ndep; }
    for(int t=0;t<ntiles;t++){
      const int x0=bounds[t], x1=bounds[t+1];
      for(int y=0;y<H;y++) for(int x=x0;x<x1;x++)
        gLabel_oracle(x,y) = gmap(oracle[t].label(x-x0,y), oracle[t].offset);
    }
  }

  // ORACLE conduit resolution (the stitch's boundary-graph pass, on the oracle tiles with a
  // full-grid drain): resolve every BOUNDARY cell to the real depression/ocean it drains into.
  // Phase 1 localwalk follows each tile's own fd to a local terminal or a seam exit; Phase 2
  // chase follows exits across tiles to a terminal. Produces the post-conduit global grid.
  rd::Array2D<dh_label_t> gLabel_oracle_pc = gLabel_oracle;
  {
    struct LW { bool terminal; dh_label_t label; int ex,ey; };
    const auto localwalk = [&](int t,int gx,int gy)->LW{
      const int x0=bounds[t];
      for(unsigned guard=0; guard<=oracle[t].label.size(); guard++){
        const dh_label_t ll = oracle[t].label(gx-x0,gy);
        if(ll!=BOUNDARY) return { true, gmap(ll,oracle[t].offset), 0,0 };
        const int8_t f = oracle[t].fd(gx-x0,gy);
        if(f!=rd::NO_FLOW){ gx+=rd::d8x[f]; gy+=rd::d8y[f]; }
        else { int nx,ny; bool toO;
          if(!drain_full(gx,gy,nx,ny,toO) || toO) return { true, OCEAN, 0,0 };
          return { false, OCEAN, nx, ny }; }
      }
      return { true, OCEAN, 0,0 };
    };
    std::map<std::pair<int,int>,LW> res;
    for(int t=0;t<ntiles;t++)
      for(int y=0;y<H;y++)
        for(int gx=bounds[t];gx<bounds[t+1];gx++)
          if(oracle[t].label(gx-bounds[t],y)==BOUNDARY) res[{gx,y}] = localwalk(t,gx,y);
    const auto chase = [&](int gx,int gy)->dh_label_t{
      for(unsigned guard=0; guard<=res.size()+1; guard++){
        const LW &r = res.at({gx,gy});
        if(r.terminal) return r.label;
        const int nt = tile_of(r.ex);
        const dh_label_t nl = oracle[nt].label(r.ex-bounds[nt], r.ey);
        if(nl!=BOUNDARY) return gmap(nl, oracle[nt].offset);
        gx=r.ex; gy=r.ey;
      }
      return OCEAN;
    };
    for(const auto &kv : res) gLabel_oracle_pc(kv.first.first, kv.first.second) = chase(kv.first.first, kv.first.second);
  }

  // ORACLE outlet database (the stitch's outlet step, on the oracle post-conduit grid): one
  // entry per depression pair, holding the outlet = the higher-elevation cell of the pair,
  // keeping the LOWEST such max per pair. Intra-tile adjacencies, then
  // Barnes' HandleEdge across each seam. This is the object the distributed build must rebuild.
  // Tie-break: the order of dephier/sill.hpp, which does not depend on the order of the visits, so the
  // distributed merge -- which visits pairs in rank order, not row-major -- picks the same sill.
  // Re-derive the oracle outlet set from the resolved oracle labels via the shared scan (dh_outlets.hpp,
  // ENH-5): intra-tile D8, then HandleEdge across each seam, reading the full grid. Same reduce + skip
  // rules as the distributed path below and the stitch (that shared code is the whole point of ENH-5).
  OutletDB<int64_t> odb;
  {
    const auto label  = [&](int x,int y){ return gLabel_oracle_pc(x,y); };
    const auto elev   = [&](int x,int y){ return full(x,y); };
    const auto cidx   = [&](int x,int y){ return (int64_t)full.xyToI(x,y); };
    const auto nodata = [&](int x,int y){ return full.isNoData(x,y); };
    const auto onward = [&](int x,int y){ return OnwardElev(x,y,W,H, elev, is_ocean_full); };
    OutletScanIntra(odb, 0, W, W, H, label, elev, cidx, nodata, onward,
                      [&](int x,int nx){ return tile_of(x)==tile_of(nx); });
    for(size_t b=1;b+1<bounds.size();b++){
      const int cA=bounds[b]-1, cB=bounds[b];
      OutletScanSeam(odb, H,
        [&](int y){return gLabel_oracle_pc(cA,y);},[&](int y){return full(cA,y);},[&](int y){return (int64_t)full.xyToI(cA,y);},[&](int y){return full.isNoData(cA,y);},[&](int y){return onward(cA,y);},
        [&](int y){return gLabel_oracle_pc(cB,y);},[&](int y){return full(cB,y);},[&](int y){return (int64_t)full.xyToI(cB,y);},[&](int y){return full.isNoData(cB,y);},[&](int y){return onward(cB,y);});
    }
  }

  // ---- DISTRIBUTED: one thread-rank per tile, BOUNDARY from a 1-column halo ----
  std::map<OutKey,OutVal>         outlet_db_dist;             // rank 0's merged outlet DB (read in verify)
  dh::DepressionHierarchy<float>  Gdist;                      // rank 0's assembled global hierarchy (leaves)
  dh_label_t                      n_global_r0 = 0;            // rank 0's global depression count (incl. ocean)
  // Flat-label reconciliation (ENH-8): reproduce serial's EXACT flat-label partition across seams so the tiled
  // build is bit-identical to serial (not just volume-correct). Implemented as the fully per-rank chained-halo
  // replay; the historical rank-0 whole-grid gather ("v1") was retired 2026-07-30 -- this path is strictly
  // more correct (it fixed v1's findSet(NO_VALUE) crash on some tilings) AND lighter (O(N/P) vs O(N)).
  // Default OFF => unchanged byte-for-byte.
  const bool flat_replay = std::getenv("DH_FLAT_PARTITION_REPLAY")!=nullptr;

  // The per-rank pipeline: build a RankCtx, then run the stages in order. Each stage reads/writes
  // ctx members (and the rank-0 aggregates passed by reference); no rank reads a foreign tile
  // interior. This is a straight transcription of the eng-doc component order.
  auto rank_main = [&](){
    RankCtx ctx(full, bounds, W, H, ntiles, ocean_level, halo_cap, c::CommRank());

    setup_tile(ctx);                              // own columns, ocean labels, halo exchange, BOUNDARY pre-label
    flood_tile(ctx);                              // Phase A/B/C on this tile's own columns
    remap_namespace(ctx, n_global_r0);            // per-tile counts -> global offsets (ctx.myoffset)
    build_global_labels(ctx);                     // this rank's slice into the global namespace (ctx.glab)

    resolve_conduits(ctx);                        // resolve BOUNDARY cells across seams (ctx.glab_pc)

    if(flat_replay) reconcile_flats(ctx, n_global_r0);   // ENH-8: reproduce serial's exact flat-label partition

    build_outlets(ctx, outlet_db_dist);           // intra + seam outlet DBs, merged to rank 0

    gather_and_assemble(ctx, flat_replay, n_global_r0, Gdist);   // ship leaf records -> rank 0's Gdist

    construct_hierarchy_and_volumes(ctx, outlet_db_dist, Gdist);  // Phase C + distributed Phase D volumes
    fix_flowdirs(ctx);                            // seam flowdir fix-up + ENH-1 per-rank flats (ctx.gfix)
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
    s.nboundary=R.nboundary; s.ndep=R.ndep; s.offset=R.offset;
    s.label.resize(nn); s.glab.resize(nn); s.glab_pc.resize(nn); s.fd.resize(nn); s.gfix.resize(nn);
    for(int i=0;i<nn;i++){ s.label[i]=R.label(i); s.glab[i]=R.glab(i); s.glab_pc[i]=R.glab_pc(i); s.fd[i]=R.fd(i); s.gfix[i]=R.gfix(i); }
    c::CommSend(s, 0, TAG_DISTSLICE);
    commt::CommShutdown();
    return 0;
  }
  for(int t=1;t<ntiles;t++){
    DistSlice s; c::CommRecv(s, t, TAG_DISTSLICE);
    auto &R = dist[t]; const int nn=s.w*s.h;
    R.nboundary=s.nboundary; R.ndep=s.ndep; R.offset=s.offset;
    R.label  =rd::Array2D<dh_label_t>(s.w,s.h); R.glab=rd::Array2D<dh_label_t>(s.w,s.h);
    R.glab_pc=rd::Array2D<dh_label_t>(s.w,s.h); R.fd  =rd::Array2D<int8_t>(s.w,s.h);
    R.gfix   =rd::Array2D<int8_t>(s.w,s.h);
    for(int i=0;i<nn;i++){ R.label(i)=s.label[i]; R.glab(i)=s.glab[i]; R.glab_pc(i)=s.glab_pc[i]; R.fd(i)=s.fd[i]; R.gfix(i)=s.gfix[i]; }
  }
#endif

  // ---- verify: distributed label+fd must equal the full-grid oracle, cell for cell ----
  long ldiff=0, fdiff=0, cells=0, nb_o=0, nb_d=0;
  for(int t=0;t<ntiles;t++){
    nb_o += oracle[t].nboundary; nb_d += dist[t].nboundary;
    for(unsigned i=0;i<oracle[t].label.size();i++){
      cells++;
      if(oracle[t].label(i)!=dist[t].label(i)) ldiff++;
      if(oracle[t].fd(i)   !=dist[t].fd(i))    fdiff++;
    }
  }
  const bool phaseab_ok = (ldiff==0 && fdiff==0);
  std::cout<<(phaseab_ok ? "MPI-PHASEAB-MATCH " : "MPI-PHASEAB-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" label_diff="<<ldiff<<" fd_diff="<<fdiff<<"/"<<cells
           <<" boundary(oracle="<<nb_o<<" dist="<<nb_d<<")\n";

  // ---- remap check: global offsets + the assembled global label grid (pre-conduit) must
  // equal the stitch's assembly, cell for cell. ----
  long odiff=0, gdiff=0;
  rd::Array2D<dh_label_t> gLabel_dist(W, H, OCEAN);
  for(int t=0;t<ntiles;t++){
    if(dist[t].offset != oracle[t].offset) odiff++;
    const int x0=bounds[t], x1=bounds[t+1];
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++)
      gLabel_dist(x,y) = dist[t].glab(x-x0,y);
  }
  for(unsigned i=0;i<gLabel_oracle.size();i++)
    if(gLabel_oracle(i)!=gLabel_dist(i)) gdiff++;
  const bool remap_ok = (odiff==0 && gdiff==0);
  std::cout<<(remap_ok ? "MPI-REMAP-MATCH " : "MPI-REMAP-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" offset_diff="<<odiff<<"/"<<ntiles
           <<" glabel_diff="<<gdiff<<"/"<<cells<<" n_global="<<(oracle[ntiles-1].offset+oracle[ntiles-1].ndep)<<"\n";

  // ---- conduit check: the resolved global label grid (BOUNDARY cells now resolved) must
  // equal the stitch's post-conduit grid, cell for cell. ----
  long cdiff=0, nboundary=0;
  rd::Array2D<dh_label_t> gLabel_dist_pc(W, H, OCEAN);
  for(int t=0;t<ntiles;t++){
    const int x0=bounds[t], x1=bounds[t+1];
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++)
      gLabel_dist_pc(x,y) = dist[t].glab_pc(x-x0,y);
  }
  for(unsigned i=0;i<gLabel_oracle_pc.size();i++){
    if(gLabel_oracle(i)==BOUNDARY) nboundary++;          // cells the conduit had to resolve
    if(gLabel_oracle_pc(i)!=gLabel_dist_pc(i)) cdiff++;
  }
  const bool conduit_ok = (cdiff==0);
  std::cout<<(conduit_ok ? "MPI-CONDUIT-MATCH " : "MPI-CONDUIT-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" conduit_diff="<<cdiff<<"/"<<cells
           <<" boundary_resolved="<<nboundary<<"\n";

  // ---- outlet check: the merged distributed outlet DB must equal the stitch's, pair for pair.
  // Break out cell-only diffs (same pair, same outlet elevation, different equal-elev cell) --
  // those are order-dependent tie choices that may or may not perturb the final tree. ----
  long pair_missing=0, elev_diff=0, cell_only=0, extra=0;
  for(const auto &kv : odb.db){
    const auto it = outlet_db_dist.find(kv.first);
    if(it==outlet_db_dist.end()){ pair_missing++; continue; }
    if(it->second.out_elev != kv.second.out_elev) elev_diff++;
    else if(!(it->second == kv.second))           cell_only++;   // the cell, or the ground beyond it
  }
  for(const auto &kv : outlet_db_dist) if(!odb.db.count(kv.first)) extra++;
  const bool outlet_ok = (pair_missing==0 && elev_diff==0 && cell_only==0 && extra==0);
  std::cout<<(outlet_ok ? "MPI-OUTLET-MATCH " : "MPI-OUTLET-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" pairs="<<odb.db.size()
           <<" missing="<<pair_missing<<" extra="<<extra
           <<" elev_diff="<<elev_diff<<" cell_only_diff="<<cell_only<<"\n";

  // ---- tree check: rank_main already assembled the hierarchy (grid-free Phase C) and computed
  // volumes with the DISTRIBUTED Phase D (each rank's own cells, reduced to rank 0) -- no rank
  // read a foreign tile's interior. Here we only contract seam artifacts and require the
  // canonical signature (which includes per-node cell_count and dep_vol) to equal serial's. ----
  // Retire the collapse under the flat-label replay: with the correct partition, outlets->ConstructHierarchyAndVolumes build
  // serial's tree with no seam artifacts and the empty-leaf drop already compacted, so the collapse's
  // seam-dependent passes would only dissolve REAL structure -- exactly as retired in the stitch.
  const int n_collapsed = flat_replay ? 0 : CollapseSeamArtifacts(Gdist, full, bounds);

  // serial ground truth (tree + per-cell flowdirs)
  auto s_label = ocean_labels(full, ocean_level);
  rd::Array2D<int8_t> s_fd(W, H, rd::NO_FLOW);
  auto S = dh::GetDepressionHierarchy<float,rd::Topology::D8>(full, s_label, s_fd);
  ResolveFlatFlowdirs(full, s_fd);                     // serial uses the same deterministic flat routing

  const std::string sig_dist = dhtest::canonicalize(Gdist);
  const std::string sig_serial = dhtest::canonicalize(S);
  const auto iv_d = dhtest::invariants(Gdist);
  const auto iv_s = dhtest::invariants(S);
  const bool tree_ok = (sig_dist==sig_serial);
  std::cout<<(tree_ok ? "MPI-TREE-MATCH " : "MPI-TREE-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" collapsed="<<n_collapsed
           <<" nodes(serial="<<iv_s.n_nodes<<" dist="<<iv_d.n_nodes<<")"
           <<" total_dep_vol(serial="<<iv_s.total_dep_vol<<" dist="<<iv_d.total_dep_vol<<")\n";

  // ---- decomposition-correctness diagnostic: the NODE COUNT ----
  // The depression tree is split-invariant: a correct build has the SAME set of depressions no matter
  // where the tile seams fall, so its node count is independent of the decomposition. An unequal node
  // count is therefore a NECESSARY-condition symptom that the split changed the tree -- weaker than the
  // full canonical signature but a real structural signal. It flags TWO things, which the diff must
  // separate by hand:
  //   (1) genuine seam artifacts the collapse pass failed to contract -- a spurious extra depression
  //       (Corsica coastal leaf pre-NoData-fix; testdem8 rim fragment pre-Pass-B2; the residual
  //       split-10 kerry cases). These are real bugs to chase; the collapse should make node count agree.
  //   (2) the STRUCTURAL sub-class of the ConstructHierarchyAndVolumes tie-break: at a TIED outlet elevation two basins may be
  //       rebuilt either as co-equal children of a META or with one ocean_linked into the other -- SAME
  //       depressions and volume, but meta-vs-ocean_linked changes the node count (kerry_test2: serial
  //       meta+2 leaves vs stitch 1 leaf + 1 ocean_linked, 4 vs 3 nodes). This CHANGES serial output ->
  //       Richard-coordinated, acceptable under the volume-correct+valid-tree bar.
  // (So node count does NOT cleanly isolate "decomposition bug" from all tie-break noise: only the
  // pure-ORDERING tie-break sub-class preserves node count -- those show DIFFER but DECOMP-CORRECT, e.g.
  // kerry_test4 splits 3/8. The meta-vs-ocean_linked sub-class does not.) At GEBCO scale there is no
  // serial to diff; the same invariant then powers a serial-free self-check -- build at two splits, node
  // counts must agree (a mismatch there is class (1) or (2), never a decomposition that is actually right).
  const bool decomp_ok = (iv_d.n_nodes == iv_s.n_nodes);
  std::cout<<(decomp_ok ? "MPI-DECOMP-CORRECT " : "MPI-DECOMP-INCORRECT ")<<in_name
           <<" ranks="<<ntiles<<" nodes(serial="<<iv_s.n_nodes<<" dist="<<iv_d.n_nodes<<")\n";

  // Volume-correctness verdict (VOL-MATCH/VOL-DIFFER): total depression volume vs serial -- the acceptance
  // bar for cases NOT bit-identical to serial (bowl-interior ENH-2 splits, the tie-break class): they are
  // volume-correct + valid-tree by design even when the tree DIFFERs. Small relative tolerance absorbs the
  // distributed PhaseD's per-rank summation order; an open depression (inf) or a lost basin -> DIFFER.
  const double v_s = iv_s.total_dep_vol, v_d = iv_d.total_dep_vol;
  const bool vol_ok = std::isfinite(v_s) && std::isfinite(v_d) &&
                      std::fabs(v_d - v_s) <= 1e-6 * std::max(1.0, std::fabs(v_s));
  std::cout<<(vol_ok ? "MPI-VOL-MATCH " : "MPI-VOL-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" total_dep_vol(serial="<<v_s<<" dist="<<v_d<<")\n";

  // ---- flowdir check: each rank now resolves ITS flats per-rank (ENH-1, ResolveFlatFlowdirsRelaxedPerRank in
  // rank_main above) using a 1-column seam exchange + convergence all-reduce -- so no rank ever holds a
  // full-grid field. Here we only ASSEMBLE the per-rank results for the differential check; the flat pass
  // no longer runs centrally. Must equal serial (ResolveFlatFlowdirs on the full grid), cell for cell. ----
  rd::Array2D<int8_t> gFix(W, H, rd::NO_FLOW);
  for(int t=0;t<ntiles;t++){
    const int x0=bounds[t], x1=bounds[t+1];
    for(int y=0;y<H;y++) for(int x=x0;x<x1;x++)
      gFix(x,y) = dist[t].gfix(x-x0,y);
  }
  (void)halo_cap;                              // option 2 (now per-rank) supersedes option 3's cap; arg kept for compat
  long fd_land=0, fd_diff=0;
  rd::Array2D<int8_t> sdf(W,H,rd::NO_FLOW); rd::d8_flow_directions(full, sdf);   // to split diffs flat vs non-flat
  long fd_flat=0;                             // diffs at FLAT cells = the per-rank flat resolution's own error
  for(unsigned i=0;i<full.size();i++){
    if(full.isNoData(i)) continue;
    fd_land++;
    if(gFix(i)!=s_fd(i)){ fd_diff++; if(sdf(i)==rd::NO_FLOW) fd_flat++; }
  }
  const bool flowdir_ok = (fd_diff==0);
  std::cout<<(flowdir_ok ? "MPI-FLOWDIR-MATCH " : "MPI-FLOWDIR-DIFFER ")<<in_name
           <<" ranks="<<ntiles<<" fd_diff="<<fd_diff<<"/"<<fd_land<<" flat_diff="<<fd_flat<<"\n";

  const int rc = (phaseab_ok && remap_ok && conduit_ok && outlet_ok && tree_ok && flowdir_ok) ? 0 : 1;
  commt::CommShutdown();                      // process lifecycle (MPI_Finalize; no-op for the shim)
  return rc;
}
