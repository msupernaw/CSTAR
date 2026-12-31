// c++ -std=c++17 -Ipackages/cpp/include examples/selectivity.cpp -o build/selectivity_example
#include <cstar/selectivity.hpp>
#include <iostream>
int main() {
    using namespace cstar::selectivity;
    std::vector<double> grid;
    for (int x=0;x<=10;++x) grid.push_back(x);
    auto curve=[](double x){return selectivity_double_logistic(x,3,1,7,1);};
    auto raw=selectivity_on_grid(grid,curve),scaled=selectivity_on_grid(grid,curve,true);
    std::cout << "coordinate,raw_double_logistic,grid_normalized\n";
    for (std::size_t i=0;i<grid.size();++i)
        std::cout << grid[i] << ',' << raw[i] << ',' << scaled[i] << '\n';
    if (*std::max_element(raw.begin(),raw.end()) >= 1 || *std::max_element(scaled.begin(),scaled.end()) != 1) return 1;
    auto table=[](double x){return selectivity_tabulated(x,{0,5,10},{0,2,1},"zero");};
    if (table(5) != 2 || table(11) != 0) return 1;
    auto normalized=selectivity_on_grid(grid,table,true);
    return *std::max_element(normalized.begin(),normalized.end()) == 1 ? 0 : 1;
}
