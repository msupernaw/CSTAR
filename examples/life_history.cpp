// c++ -std=c++17 -Ipackages/cpp/include examples/life_history.cpp -o build/life_history_example
#include <cstar/life_history.hpp>
#include <iostream>
int main() {
    using namespace cstar::life_history;
    std::vector<double> lengths, cvs(10,.1);
    for (int age=1; age<=10; ++age) {
        double length = cstar::growth::von_bertalanffy(100,.2,0,age);
        lengths.push_back(length);
        std::cout << age << ',' << length << ',' << length_weight(length,.01,3) << ','
                  << maturity_logistic95(age,3,6) << ',' << survival(.2,age) << '\n';
    }
    auto key = age_length_key(lengths,cvs,{0,20,40,60,80,std::numeric_limits<double>::infinity()},"lognormal");
    for (const auto& row : key) {
        double sum = 0;
        for (double value : row) sum += value;
        if (std::abs(sum-1) > 1e-12) return 1;
    }
}
