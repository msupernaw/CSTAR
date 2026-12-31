// c++ -std=c++17 -Ipackages/cpp/include examples/recruitment.cpp -o build/recruitment_example
#include <cstar/recruitment.hpp>
#include <iostream>
int main() {
    using namespace cstar::recruitment;
    const double r0=100,phi0=5,h=.75,s0=r0*phi0;
    std::cout << "depletion,beverton_holt,ricker\n";
    for (double depletion : {0.0,.1,.2,.5,1.0,2.0})
        std::cout << depletion << ',' << beverton_holt_steepness(r0,phi0,h,depletion*s0) << ','
                  << ricker_steepness(r0,phi0,h,depletion*s0) << '\n';
    if (std::abs(beverton_holt_steepness(r0,phi0,h,.2*s0)-h*r0)>1e-10) return 1;
    if (std::abs(ricker_steepness(r0,phi0,h,.2*s0)-h*r0)>1e-10) return 1;
    if (std::abs(ricker_equilibrium(r0,phi0,3,s0)-r0)>1e-10) return 1;
}
