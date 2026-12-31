#include <cstar/recruitment.hpp>
#include <cstar/life_history.hpp>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <functional>
#include <map>
#include <iostream>

using namespace cstar::recruitment;
using Args = std::vector<double>;
void check(bool condition) { if (!condition) throw std::runtime_error("Recruitment check failed"); }
void close(double actual,double expected,double atol=1e-10) {
    check(std::isfinite(actual) && actual >= 0 && std::abs(actual-expected) <= atol+1e-12*std::abs(expected));
}
int main(int argc,char** argv) {
    if (argc != 2) return 1;
    const std::map<std::string,std::function<double(const Args&)>> functions = {
        {"constant_recruitment", [](const Args& a) { check(a.size() == 1); return constant_recruitment(a[0]); }},
        {"beverton_holt", [](const Args& a) { check(a.size() == 3); return beverton_holt(a[0],a[1],a[2]); }},
        {"beverton_holt_steepness", [](const Args& a) { check(a.size() == 4); return beverton_holt_steepness(a[0],a[1],a[2],a[3]); }},
        {"ricker", [](const Args& a) { check(a.size() == 3); return ricker(a[0],a[1],a[2]); }},
        {"ricker_equilibrium", [](const Args& a) { check(a.size() == 4); return ricker_equilibrium(a[0],a[1],a[2],a[3]); }},
        {"ricker_steepness", [](const Args& a) { check(a.size() == 4); return ricker_steepness(a[0],a[1],a[2],a[3]); }},
        {"beverton_holt_dep", [](const Args& a) { check(a.size() == 4); return beverton_holt_dep(a[0],a[1],a[2],a[3]); }},
        {"shepherd", [](const Args& a) { check(a.size() == 4); return shepherd(a[0],a[1],a[2],a[3]); }},
        {"deriso", [](const Args& a) { check(a.size() == 4); return deriso(a[0],a[1],a[2],a[3]); }},
    };
    for (const std::string filename : {"recruitment.csv","recruitment_invalid.csv"}) {
        std::ifstream input(std::string(argv[1])+"/"+filename);
        check(input.good());
        std::string line; std::getline(input,line);
        int count=0;
        while (std::getline(input,line)) {
            std::istringstream row(line); std::vector<std::string> cells; std::string cell;
            while (std::getline(row,cell,',')) cells.push_back(cell);
            check(cells.size() == 6);
            Args args;
            for (int i=1;i<=4;++i) if (!cells[i].empty()) args.push_back(std::strtod(cells[i].c_str(),nullptr));
            const auto& fn = functions.at(cells[0]);
            if (filename == "recruitment_invalid.csv") {
                bool rejected=false;
                try { fn(args); } catch (const std::invalid_argument&) { rejected=true; }
                if (!rejected) std::cerr << "Not rejected: " << cells[0] << " row " << count+1 << '\n';
                check(rejected);
            } else {
                try { close(fn(args),std::strtod(cells[5].c_str(),nullptr),1e-323); }
                catch (...) { std::cerr << "Failed: " << cells[0] << " row " << count+1 << '\n'; throw; }
            }
            ++count;
        }
        check(count>0);
        std::cout << count << " " << filename << " cases passed\n";
    }
    const double r0=100,phi0=5,s0=r0*phi0;
    for (double h : {.2,.3,.75,.99,std::nextafter(1.0,0.0)}) {
        close(beverton_holt_steepness(r0,phi0,h,s0),r0);
        close(beverton_holt_steepness(r0,phi0,h,.2*s0),h*r0);
    }
    for (double h : {.2,.3,.75,1.0,2.0}) {
        double a=std::log(5*h)/.8;
        close(ricker_steepness(r0,phi0,h,s0),r0);
        close(ricker_steepness(r0,phi0,h,.2*s0),h*r0);
        for (double s : {0.0,1.0,50.0,100.0,500.0,1000.0}) {
            close(ricker(std::exp(a)/phi0,a/s0,s),ricker_equilibrium(r0,phi0,a,s));
            close(ricker_equilibrium(r0,phi0,a,s),ricker_steepness(r0,phi0,h,s));
        }
    }
    for (double h : {.3,.75,.99}) for (double s : {0.0,1.0,50.0,100.0,500.0,1000.0})
        close(beverton_holt(4*h*r0/(5*h-1),s0*(1-h)/(5*h-1),s),beverton_holt_steepness(r0,phi0,h,s));
    for (double s : {0.0,.1,1.0,10.0,100.0}) {
        close(shepherd(2,50,1,s),beverton_holt(100,50,s));
        close(deriso(2,.1,-1,s),beverton_holt(20,10,s));
        close(deriso(2,.1,0,s),ricker(2,.1,s));
        for (double c : {-1e-10,1e-10}) close(deriso(2,.1,c,s),ricker(2,.1,s),1e-7);
        close(beverton_holt_dep(100,50,1,s),beverton_holt(100,50,s));
        close(beverton_holt_steepness(100,5,.2,s),s/5);
        close(ricker_steepness(100,5,.2,s),s/5);
        close(beverton_holt(100,50,s),beverton_holt(100,500,s*10));
        close(ricker(2,.1,s),ricker(.2,.01,s*10));
    }
    close(beverton_holt_dep(100,100,2,10),50);
    double previous_bh=0,previous_dep=0;
    for (int s=0;s<100;++s) {
        double bh=beverton_holt(100,50,s),dep=beverton_holt_dep(100,100,2,s);
        check(bh>=previous_bh && dep>=previous_dep && bh<=100 && dep<=100);
        previous_bh=bh; previous_dep=dep;
    }
    check(ricker(2,.1,10)>ricker(2,.1,20));
    double spawning=0;
    for (int age=1;age<=10;++age)
        spawning += 1000*cstar::life_history::length_weight(cstar::growth::von_bertalanffy(100,.2,0,age),.01,3)*
                    cstar::life_history::maturity_logistic95(age,3,6);
    close(beverton_holt(1000,spawning,spawning),500);
}
