// PROOF / regression guard for the flat-label PARTITION rule (SPLIT_INVARIANT_FLATS_PLAN.md ROAD A).
// The replay that the tiled builds use (dh_replay.hpp), over the whole grid, compared partition-wise
// (namespace-free) to serial over EVERY land cell. If this ever prints PARTITION-DIFFER the flood's order
// changed and the DH_FLAT_PARTITION_REPLAY pass of dephier_stitch and dephier_mpi would no longer reproduce
// serial. Exits nonzero on any PARTITION-DIFFER so it can gate as a CTest.
#include "dh_replay.hpp"
#include <dephier/dephier.hpp>
#include <richdem/common/Array2D.hpp>
#include <algorithm>
#include <iostream>
#include <map>
#include <vector>

namespace rd = richdem;
namespace dh = richdem::dephier;
using dh::dh_label_t; using dh::OCEAN; using dh::NO_DEP;

int main(int argc, char**argv){
  if(argc!=3){ std::cerr<<"usage: "<<argv[0]<<" <dem> <ocean_level>\n"; return 2; }
  rd::Array2D<float> dem(argv[1]);
  const float ocean_level = std::stod(argv[2]);
  const int W=dem.width(), H=dem.height();
  const auto is_ocean=[&](int x,int y){ return dem.isNoData(x,y) || dem(x,y)==ocean_level; };

  // Serial ground truth: leaf-label grid from the flood.
  rd::Array2D<dh_label_t> s_label(W,H,NO_DEP);
  for(int y=0;y<H;y++) for(int x=0;x<W;x++) if(is_ocean(x,y)) s_label(x,y)=OCEAN;
  rd::Array2D<int8_t> s_fd(W,H,rd::NO_FLOW);
  auto S = dh::GetDepressionHierarchy<float,rd::Topology::D8>(dem, s_label, s_fd);

  // ---- full pit-up replay ----
  const auto replayed = ReplayFloodLabels(0, W, W, H, [&](int x,int y){ return dem(x,y); }, is_ocean);
  const auto r = [&](int x,int y){ return replayed[(std::size_t)x*H+y]; };

  // ---- partition compare over ALL land cells (namespace-free bijection s_label <-> r) ----
  std::map<dh_label_t,replay_pit_t> s2r; std::map<replay_pit_t,dh_label_t> r2s;
  s2r[OCEAN]=REPLAY_OCEAN; r2s[REPLAY_OCEAN]=OCEAN;
  long land=0, merge=0, split=0;
  for(int y=0;y<H;y++) for(int x=0;x<W;x++){
    if(is_ocean(x,y)) continue; land++;
    const dh_label_t s=s_label(x,y); const auto rr=r(x,y);
    // OCEAN vs basin is a real difference; count it in both directions.
    auto a=s2r.find(s); if(a==s2r.end()) s2r[s]=rr; else if(a->second!=rr) merge++;
    auto b=r2s.find(rr); if(b==r2s.end()) r2s[rr]=s; else if(b->second!=s) split++;
  }
  const bool ok = (merge+split==0);
  std::cout<<argv[1]<<": land="<<land<<" partition serial-merges(replay-splits)="<<merge
           <<" replay-merges(serial-splits)="<<split
           <<(ok?"  PARTITION-MATCH":"  PARTITION-DIFFER")<<"\n";
  int shown=0;
  for(int y=0;y<H && shown<8;y++) for(int x=0;x<W && shown<8;x++){
    if(is_ocean(x,y)) continue; const dh_label_t s=s_label(x,y); const auto rr=r(x,y);
    if(s2r[s]!=rr || r2s[rr]!=s){
      std::cout<<"  ("<<x<<","<<y<<") elev="<<dem(x,y)<<" serial="<<(long)s<<" replay="<<(long)rr<<"\n"; shown++; }
  }
  return ok ? 0 : 1;
}
