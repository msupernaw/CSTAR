#include <cstar/selectivity.hpp>
#include <cstar/life_history.hpp>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <functional>
#include <map>
#include <iostream>
#include <limits>

using namespace cstar::selectivity;
using Values=std::vector<double>;
void check(bool condition) { if (!condition) throw std::runtime_error("Selectivity check failed"); }
void close(double actual,double expected) {
    check(std::isfinite(actual) && actual >= 0 && std::abs(actual-expected) <= 1e-323+1e-12*std::abs(expected));
}
std::vector<std::string> split(const std::string& line,char delimiter) {
    std::vector<std::string> cells; std::string cell; std::istringstream row(line);
    while (std::getline(row,cell,delimiter)) cells.push_back(cell);
    return cells;
}
Values vector(const std::string& text) {
    Values result;
    for (const auto& cell : split(text,'|')) result.push_back(std::strtod(cell.c_str(),nullptr));
    return result;
}
int main(int argc,char** argv) {
    if (argc != 2) return 1;
    const std::map<std::string,std::function<double(const Values&)>> functions={
        {"selectivity_logistic", [](const Values& v) { check(v.size() == 3); return selectivity_logistic(v[0],v[1],v[2]); }},
        {"selectivity_logistic95", [](const Values& v) { check(v.size() == 3); return selectivity_logistic95(v[0],v[1],v[2]); }},
        {"selectivity_double_logistic", [](const Values& v) { check(v.size() == 5); return selectivity_double_logistic(v[0],v[1],v[2],v[3],v[4]); }},
        {"selectivity_normal", [](const Values& v) { check(v.size() == 3); return selectivity_normal(v[0],v[1],v[2]); }},
        {"selectivity_double_normal", [](const Values& v) { check(v.size() == 4); return selectivity_double_normal(v[0],v[1],v[2],v[3]); }},
    };
    for (const std::string filename : {"selectivity.csv","selectivity_invalid.csv"}) {
        std::ifstream input(std::string(argv[1])+"/"+filename); check(input.good());
        std::string line; std::getline(input,line); int count=0;
        while (std::getline(input,line)) {
            auto cells=split(line,','); check(cells.size() == 7);
            Values args;
            for (int i=1;i<=5;++i) if (!cells[i].empty()) args.push_back(std::strtod(cells[i].c_str(),nullptr));
            const auto& fn=functions.at(cells[0]);
            if (filename == "selectivity_invalid.csv") {
                bool rejected=false; try { fn(args); } catch (const std::invalid_argument&) { rejected=true; }
                check(rejected);
            } else {
                try { double actual=fn(args);close(actual,std::strtod(cells[6].c_str(),nullptr));check(actual<=1); }
                catch (...) { std::cerr << "Failed: " << cells[0] << " row " << count+1 << '\n';throw; }
            }
            ++count;
        }
        check(count>0);std::cout << count << " " << filename << " cases passed\n";
    }
    std::ifstream input(std::string(argv[1])+"/selectivity_vectors.csv");check(input.good());
    std::string line;std::getline(input,line);int count=0;
    while (std::getline(input,line)) {
        auto cells=split(line,',');check(cells.size() == 6);
        auto fn=[&]() -> Values {
            if (cells[0] == "normalize_selectivity") return normalize_selectivity(vector(cells[3]));
            check(cells[0] == "selectivity_tabulated");
            return {selectivity_tabulated(std::strtod(cells[1].c_str(),nullptr),vector(cells[2]),vector(cells[3]),cells[4])};
        };
        if (cells[5] == "error") {
            bool rejected=false;try { fn(); } catch (const std::invalid_argument&) { rejected=true; }
            check(rejected);
        } else {
            auto actual=fn(),expected=vector(cells[5]);check(actual.size() == expected.size());
            for (std::size_t i=0;i<actual.size();++i) close(actual[i],expected[i]);
        }
        ++count;
    }
    check(count>0);std::cout << count << " selectivity vector cases passed\n";
    double previous=0;
    for (int x=-10;x<=20;++x) {
        double value=selectivity_logistic(x,5,.7);check(value>=previous);previous=value;
        close(value,cstar::life_history::maturity_logistic(x,5,.7));
        close(selectivity_logistic95(x,5,10),selectivity_logistic(x,5,std::log(19.0)/5));
        close(selectivity_normal(x,5,2),selectivity_double_normal(x,5,2,2));
        close(selectivity_normal(5-x,5,2),selectivity_normal(5+x,5,2));
        close(selectivity_double_logistic(x,-2,1,2,1),selectivity_double_logistic(-x,-2,1,2,1));
    }
    close(selectivity_normal(5,5,2),1);close(selectivity_double_normal(5,5,1,3),1);
    close(selectivity_double_normal(4,5,1,3),selectivity_double_normal(8,5,1,3));
    close(selectivity_logistic95(10,5,10),.95);check(selectivity_double_logistic(40,0,1,0,1)>0);
    Values grid={4,0,2,2,-1};auto curve=[](double x){ return selectivity_double_logistic(x,0,1,4,1); };
    auto raw=selectivity_on_grid(grid,curve),scaled=selectivity_on_grid(grid,curve,true);
    double maximum=*std::max_element(raw.begin(),raw.end());check(maximum<1);
    check(*std::max_element(scaled.begin(),scaled.end()) == 1);
    for (std::size_t i=0;i<grid.size();++i) {close(raw[i],curve(grid[i]));close(scaled[i],raw[i]/maximum);}
    check(grid == Values({4,0,2,2,-1}));
    check(selectivity_on_grid({0,1},[](double){return 0;}) == Values({0,0}));
    check(normalize_selectivity({2,4,1}) == Values({.5,1,.25}));
    check(selectivity_on_grid({1,2},[](double x){return selectivity_normal(x,0,1);},true)[0] == 1);
    double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    const std::vector<std::function<void()>> invalid={
        [&]{selectivity_on_grid({},curve);},[&]{selectivity_on_grid({nan},curve);},
        []{selectivity_on_grid({0},[](double){return -1;});},
        [=]{selectivity_on_grid({0},[=](double){return nan;});},
        [=]{selectivity_on_grid({0},[=](double){return inf;});},
        []{selectivity_on_grid({0},[](double){return 0;},true);}
    };
    for (const auto& fn : invalid) {
        bool rejected=false;try { fn(); } catch (const std::invalid_argument&) { rejected=true; }
        check(rejected);
    }
    Values knots={0,1,2},values={2,4,0};
    for (std::size_t i=0;i<knots.size();++i) check(selectivity_tabulated(knots[i],knots,values) == values[i]);
    check(selectivity_tabulated(0,knots,values,"zero") == 2);check(selectivity_tabulated(-1,knots,values,"zero") == 0);
    for (double x : {-1.0,0.0,.25,1.0,1.75,2.0,3.0}) {
        close(selectivity_tabulated(x,knots,values),selectivity_tabulated(x*10,{0,10,20},values));
        close(selectivity_logistic(x,1,2),selectivity_logistic(x*10,10,.2));
        close(selectivity_normal(x,1,2),selectivity_normal(x*10,10,20));
    }
    check(knots == Values({0,1,2}) && values == Values({2,4,0}));
}
