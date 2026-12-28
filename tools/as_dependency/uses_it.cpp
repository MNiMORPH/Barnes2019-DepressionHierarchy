// What another model does with this library after add_subdirectory: includes the headers, with a RichDEM of its own.
#include <dephier/network_of_cells.hpp>
#include <cstdio>
namespace dh = richdem::dephier;
int main(){
  dh::ListedCells cells{{0,1,2,3,4,5}, {0,0,0,0,0,0}, {3,1,5,2,4,3.5}, {1,1,1,1,1,1}, {0,0,0,0,0,0}};
  const auto net = dh::NetworkOfCells(cells, [](int x, int y, float){ if(y!=0) return dh::Exit{}; return x<0 ? dh::Exit{2, 3.0f} : dh::Exit{1, 0.0f}; });
  const auto h = dh::GetNetworkDepressionHierarchy(net);
  const auto order = dh::CellsInFillingOrder(net, h);
  std::printf("%zu depressions, %zu cells in filling order\n", h.deps.size()-1, order.cell.size());
}
