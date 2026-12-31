// c++ -std=c++17 -Ipackages/cpp/include examples/catch_inversion.cpp -o build/catch_inversion_example
// Single-year known-rate recovery; lengths cm, weights grams, supplied abundance.
#include <cstar/catch_inversion.hpp>
#include <cstar/life_history.hpp>
#include <cstar/selectivity.hpp>
#include <iostream>
int main(){
    namespace ci=cstar::catch_inversion;
    ci::Vector numbers={1000,800,600,400,200,100},natural(6,.2),weights,maturity,shares={.6,.4};ci::Matrix selectivity(2);
    for(int a=1;a<=6;++a){
        weights.push_back(cstar::life_history::length_weight(cstar::growth::von_bertalanffy(80,.2,0,a),.01,3));
        maturity.push_back(cstar::life_history::maturity_logistic95(a,3,5));
        selectivity[0].push_back(cstar::selectivity::selectivity_logistic95(a,2,4));
        selectivity[1].push_back(cstar::selectivity::selectivity_double_normal(a,4,1.5,2));
    }
    const double known_level=.35;
    auto forward=ci::catch_at_fishing_level(numbers,natural,selectivity,shares,weights,known_level);
    auto answer=ci::solve_catch_target(numbers,natural,selectivity,shares,weights,forward.total_catch_biomass,"biomass",0,2);
    std::cout<<answer.status<<",F="<<answer.fishing_level<<",catch="<<answer.achieved_catch<<",residual="<<answer.residual<<'\n';
    if(!answer.converged || std::abs(answer.fishing_level-known_level)>2e-8)return 1;
    auto recovered=ci::catch_at_fishing_level(numbers,natural,selectivity,shares,weights,answer.fishing_level);
    auto year=cstar::population::annual_population_step(numbers,natural,recovered.fishing_mortality,weights,maturity,500,.25,.5);
    if(std::abs(year.total_catch_biomass-forward.total_catch_biomass)>answer.residual_tolerance+1e-8)return 1;
    auto impossible=ci::solve_catch_target({100},{.2},{{1}},{1},{2},101);
    return impossible.status=="target_above_limit" && !impossible.converged ? 0 : 1;
}
