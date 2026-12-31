// c++ -std=c++17 -Ipackages/cpp/include examples/per_recruit.cpp -o build/per_recruit_example
// Illustrative SPR target only; lengths cm, weights grams, ages 1..8 with terminal 8+.
#include <cstar/per_recruit.hpp>
#include <cstar/life_history.hpp>
#include <cstar/selectivity.hpp>
#include <iostream>
int main() {
    namespace pr=cstar::per_recruit;
    pr::Vector natural(8,.2),weights,maturity,shares={.6,.4};pr::Matrix selectivity(2);
    for(int a=1;a<=8;++a) {
        weights.push_back(cstar::life_history::length_weight(cstar::growth::von_bertalanffy(80,.2,0,a),.01,3));
        maturity.push_back(cstar::life_history::maturity_logistic95(a,3,5));
        selectivity[0].push_back(cstar::selectivity::selectivity_logistic95(a,2,4));
        selectivity[1].push_back(cstar::selectivity::selectivity_double_normal(a,4,1.5,2));
    }
    auto curve=pr::spr_curve(natural,selectivity,shares,{0,.1,.2,.4,.8},weights,maturity,.25,.5);
    std::cout<<"fishing_scale,SPR,yield_g_per_recruit\n";
    for(std::size_t i=0;i<curve.spr.size();++i)
        std::cout<<curve.fishing_levels[i]<<','<<curve.spr[i]<<','<<curve.total_yield_per_recruit[i]<<'\n';
    auto answer=pr::solve_spr_target(natural,selectivity,shares,weights,maturity,.4,0,5,.25,.5);
    std::cout<<answer.status<<",F="<<answer.fishing_level<<",SPR="<<answer.spr<<",residual="<<answer.residual<<'\n';
    if(!answer.converged || std::abs(answer.residual)>1e-10)return 1;
    pr::Vector rates;for(double share:shares)rates.push_back(answer.fishing_level*share);
    auto fishing=cstar::population::fishing_mortality_at_age(rates,selectivity);
    return std::abs(pr::spawning_potential_ratio(natural,fishing,weights,maturity,.25,.5)-.4)<=1e-10 ? 0 : 1;
}
