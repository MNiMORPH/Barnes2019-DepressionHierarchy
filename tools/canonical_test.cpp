// canonical_test -- the form in which the tiled builds are compared with serial (dh_canonical.hpp).
//   A. A hierarchy as deep as large maps make them is compared without a deep call stack.
//   B. Two hierarchies that differ in a sill cell, or in the leaf that a depression spills into, differ.
//   C. How the depressions are numbered makes no difference.
// Built without GDAL.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest.h>

#include "dh_canonical.hpp"

namespace dh = richdem::dephier;
using Deps = dh::DepressionHierarchy<float>;

// The ocean; two leaves that merge; and the merged depression, which spills to the ocean
static Deps small(){
  Deps d(4);
  d[0].pit_elev = -std::numeric_limits<float>::infinity();
  for(const int leaf : {1, 2}){
    d[leaf].pit_cell=10*leaf; d[leaf].pit_elev=leaf; d[leaf].out_cell=15; d[leaf].out_elev=5; d[leaf].parent=3;
    d[leaf].odep=3-leaf; d[leaf].geolink=3-leaf; d[leaf].cell_count=4; d[leaf].dep_vol=7;
  }
  d[3].lchild=1; d[3].rchild=2; d[3].pit_cell=10; d[3].out_cell=30; d[3].out_elev=8; d[3].parent=0; d[3].geolink=0;
  d[3].ocean_parent=true; d[3].cell_count=11; d[3].dep_vol=40;
  d[0].ocean_linked={3};
  for(dh::dh_label_t i=0;i<4;i++) d[i].dep_label=i;
  return d;
}

TEST_CASE("A. A chain of 500,000 depressions, each spilling into the next"){
  const dh::dh_label_t n=500000;
  Deps d(n+1);
  for(dh::dh_label_t i=1;i<=n;i++){
    d[i].pit_cell=i; d[i].pit_elev=1; d[i].out_cell=i; d[i].out_elev=2; d[i].parent=i-1; d[i].geolink=i-1; d[i].ocean_parent=true;
    d[i].dep_label=i;
    d[i-1].ocean_linked={i};
  }
  const auto sig = dhtest::canonicalize(d);
  CHECK(!sig.empty());
  d[n/2].out_elev=3;
  CHECK(dhtest::canonicalize(d)!=sig);
}

TEST_CASE("B. A different sill cell, or a different leaf to spill into, is a different hierarchy"){
  const auto sig = dhtest::canonicalize(small());
  { auto d=small(); d[1].out_cell=16;  CHECK(dhtest::canonicalize(d)!=sig); }
  { auto d=small(); d[3].out_cell=31;  CHECK(dhtest::canonicalize(d)!=sig); }
  { auto d=small(); d[3].geolink=1;    CHECK(dhtest::canonicalize(d)!=sig); }   // into leaf 1 on its way out, and not straight to the ocean
  { auto d=small(); d[2].pit_cell=21;  CHECK(dhtest::canonicalize(d)!=sig); }   // so leaf 1 spills into another leaf
  { auto d=small(); d[2].out_elev=6;   CHECK(dhtest::canonicalize(d)!=sig); }
}

TEST_CASE("C. The numbering of the depressions makes no difference, nor which child is the left one"){
  const auto sig = dhtest::canonicalize(small());
  CHECK(dhtest::canonicalize(dhtest::relabel(small(), {0, 2, 1, 3}))==sig);
  CHECK(dhtest::canonicalize(dhtest::relabel(small(), {0, 3, 1, 2}))==sig);
  { auto d=small(); std::swap(d[3].lchild, d[3].rchild); CHECK(dhtest::canonicalize(d)==sig); }
}

TEST_CASE("C. A hierarchy that is not a tree is refused"){
  auto d=small();
  d[0].ocean_linked={3, 3};
  CHECK_THROWS(dhtest::canonicalize(d));
}
