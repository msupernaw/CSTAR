// c++ -std=c++17 -Ipackages/cpp/include examples/population.cpp -o build/population_example
// Ages 1..6 with terminal 6+; lengths cm, weights grams, annual rates.
#include <cstar/population.hpp>
#include <cstar/life_history.hpp>
#include <cstar/recruitment.hpp>
#include <cstar/selectivity.hpp>
#include <iostream>
int main() {
    using namespace cstar::population;
    Vector weights,maturity;Matrix selectivity(2);
    for (int age=1;age<=6;++age) {
        weights.push_back(cstar::life_history::length_weight(cstar::growth::von_bertalanffy(80,.2,0,age),.01,3));
        maturity.push_back(cstar::life_history::maturity_logistic95(age,3,5));
        selectivity[0].push_back(cstar::selectivity::selectivity_logistic95(age,2,4));
        selectivity[1].push_back(cstar::selectivity::selectivity_double_normal(age,4,1.5,2));
    }
    auto fishing=fishing_mortality_at_age({.15,.1},selectivity);
    Vector initial={1000,800,600,400,200,100},recruitments(5,cstar::recruitment::constant_recruitment(500));
    auto result=project_population(initial,Vector(6,.2),fishing,weights,maturity,recruitments,.25,.5);
    std::cout << "year,biomass_start_g,spawning_biomass_g,catch_numbers,catch_biomass_g\n";
    for (std::size_t y=0;y<result.years.size();++y) {
        const auto& step=result.years[y];
        std::cout << y << ',' << step.biomass_start << ',' << step.spawning_biomass << ','
                  << step.total_catch_numbers << ',' << step.total_catch_biomass << '\n';
        double next=0,surviving=0;
        for (std::size_t a=0;a<initial.size();++a) {
            double accounted=step.survivors[a]+step.natural_deaths[a];
            for (const auto& row : step.catch_numbers) accounted+=row[a];
            if (std::abs(accounted-step.numbers_at_start[a]) > 1e-9+1e-12*step.numbers_at_start[a]) return 1;
            next+=step.numbers_next[a];surviving+=step.survivors[a];
        }
        if (std::abs(next+step.terminal_outflow-surviving-recruitments[y]) > 1e-9) return 1;
    }
    return result.numbers.size() == 6 && initial == Vector({1000,800,600,400,200,100}) ? 0 : 1;
}
