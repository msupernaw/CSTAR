#include <cstar/per_recruit.hpp>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <iostream>
#include <map>
#include <functional>
namespace pr=cstar::per_recruit;
using Vector=pr::Vector;using Matrix=pr::Matrix;
void check(bool condition) {if (!condition) throw std::runtime_error("Per-recruit check failed");}
void close(double a,double e,double atol=1e-323) {check(std::isfinite(a) && a>=0 && std::abs(a-e)<=atol+1e-12*std::abs(e));}
void close(const Vector& a,const Vector& e,double atol=1e-323) {check(a.size()==e.size());for(std::size_t i=0;i<a.size();++i)close(a[i],e[i],atol);}
std::vector<std::string> split(const std::string& text,char d) {
    std::istringstream stream(text);std::vector<std::string> result;std::string cell;
    while(std::getline(stream,cell,d))result.push_back(cell);return result;
}
Vector vector(std::string text) {
    if(text=="~" || text.empty())return {};
    std::replace(text.begin(),text.end(),';','|');Vector result;
    for(const auto& x:split(text,'|'))result.push_back(std::strtod(x.c_str(),nullptr));return result;
}
Matrix matrix(const std::string& text) {Matrix result;if(text!="~")for(const auto& row:split(text,';'))result.push_back(vector(row));return result;}
Vector flat(const Matrix& values) {Vector result;for(const auto& row:values)result.insert(result.end(),row.begin(),row.end());return result;}
std::vector<std::vector<std::string>> rows(const std::string& root,const std::string& name) {
    std::ifstream input(root+"/"+name);check(input.good());std::string line;std::getline(input,line);
    std::vector<std::vector<std::string>> result;while(std::getline(input,line))result.push_back(split(line,','));return result;
}
double number(const std::string& x) {return std::strtod(x.c_str(),nullptr);}
std::map<std::string,Vector> fields(const pr::PerRecruitResult& r) {
    return {{"numbers_per_recruit",r.numbers_per_recruit},{"total_mortality",r.total_mortality},
        {"survivors_per_recruit",r.survivors_per_recruit},{"natural_deaths_per_recruit",r.natural_deaths_per_recruit},
        {"catch_numbers_per_recruit",flat(r.catch_numbers_per_recruit)},{"yield_per_recruit",flat(r.yield_per_recruit)},
        {"fleet_catch_numbers_per_recruit",r.fleet_catch_numbers_per_recruit},{"fleet_yield_per_recruit",r.fleet_yield_per_recruit},
        {"total_catch_numbers_per_recruit",{r.total_catch_numbers_per_recruit}},{"total_yield_per_recruit",{r.total_yield_per_recruit}},
        {"biomass_per_recruit",{r.biomass_per_recruit}},{"spawning_biomass_per_recruit",{r.spawning_biomass_per_recruit}},
        {"terminal_outflow_per_recruit",{r.terminal_outflow_per_recruit}}};
}
std::map<std::string,Vector> fields(const pr::SprCurve& r) {
    return {{"fishing_levels",r.fishing_levels},{"spr",r.spr},{"spawning_biomass_per_recruit",r.spawning_biomass_per_recruit},
        {"total_yield_per_recruit",r.total_yield_per_recruit},{"fleet_yield_per_recruit",flat(r.fleet_yield_per_recruit)}};
}
int main(int argc,char** argv) {
    if(argc!=2)return 1;std::string root=argv[1];
    for(const auto& c:rows(root,"per_recruit_equilibrium.csv")) {
        if(c[2]=="error") {bool rejected=false;try{pr::equilibrium_numbers_per_recruit(vector(c[0]),c[1]=="1");}catch(const std::invalid_argument&){rejected=true;}check(rejected);}
        else close(pr::equilibrium_numbers_per_recruit(vector(c[0]),c[1]=="1"),vector(c[2]));
    }
    std::map<std::string,pr::PerRecruitResult> results;
    for(const auto& c:rows(root,"per_recruit_cases.csv")) {
        Vector m=vector(c[1]),w=vector(c[3]),mat=vector(c[4]);Matrix f=matrix(c[2]);bool plus=c[7]=="1";
        auto value=pr::per_recruit(m,f,w,mat,number(c[5]),number(c[6]),plus);results.emplace(c[0],value);
        check(value.catch_numbers_per_recruit.size()==f.size() && value.yield_per_recruit.size()==f.size());
        for(const auto& row:value.catch_numbers_per_recruit)check(row.size()==m.size());
        close(cstar::population::advance_numbers_at_age(value.numbers_per_recruit,value.total_mortality,1,plus),value.numbers_per_recruit,1e-12);
        double deaths=0;for(double d:value.natural_deaths_per_recruit)deaths+=d;
        close(deaths+value.total_catch_numbers_per_recruit+value.terminal_outflow_per_recruit,1,1e-12);
    }
    for(const auto& c:rows(root,"per_recruit_expected.csv")) {
        try{close(fields(results.at(c[0])).at(c[1]),vector(c[2]));}
        catch(...){std::cerr<<c[0]<<' '<<c[1]<<'\n';throw;}
    }
    std::map<std::string,pr::SprCurve> curves;
    for(const auto& c:rows(root,"spr_curve_cases.csv")) {
        auto m=vector(c[1]),shares=vector(c[3]),w=vector(c[4]),mat=vector(c[5]),levels=vector(c[9]);auto s=matrix(c[2]);
        double t=number(c[6]),ff=number(c[7]);bool plus=c[8]=="1";
        auto value=pr::spr_curve(m,s,shares,levels,w,mat,t,ff,plus);curves.emplace(c[0],value);
        check(value.fishing_levels==levels && value.fleet_yield_per_recruit.size()==levels.size());
        for(std::size_t i=0;i<levels.size();++i) {
            Vector rates;for(double share:shares)rates.push_back(levels[i]*share);
            auto f=cstar::population::fishing_mortality_at_age(rates,s);
            close(value.spr[i],pr::spawning_potential_ratio(m,f,w,mat,t,ff,plus));
            check(value.fleet_yield_per_recruit[i].size()==shares.size());double yield=0;
            for(double y:value.fleet_yield_per_recruit[i])yield+=y;close(yield,value.total_yield_per_recruit[i],1e-12);
        }
    }
    for(const auto& c:rows(root,"spr_curve_expected.csv"))close(fields(curves.at(c[0])).at(c[1]),vector(c[2]));
    for(const auto& c:rows(root,"spr_targets.csv")) {
        auto value=pr::solve_spr_target(vector(c[1]),matrix(c[2]),vector(c[3]),vector(c[4]),vector(c[5]),number(c[6]),
            number(c[7]),number(c[8]),number(c[9]),number(c[10]),c[11]=="1",number(c[12]),number(c[13]),std::stoi(c[14]));
        check(value.status==c[15] && value.converged==(c[15]=="converged"));
        check(std::abs(value.fishing_level-number(c[16]))<=2e-8);close(value.spr,number(c[17]),2e-10);
        check(value.residual==value.spr-value.target && value.evaluations==2+value.iterations);
        check(value.lower<=value.fishing_level && value.fishing_level<=value.upper && value.spr_lower+1e-12>=value.spr_upper);
        if(std::stoi(c[18])>=0)check(value.iterations==std::stoi(c[18]));
        if(value.converged)check(std::abs(value.residual)<=number(c[12]));
    }
    Vector m(3,.2),w={1,2,4},mat={0,.5,1};Matrix f={{.1,.2,.3},{.05,.1,.15}};
    auto value=pr::per_recruit(m,f,w,mat,.25,.5);
    auto projected=cstar::population::project_population(Vector(3,0),m,f,w,mat,Vector(300,1),.25,.5);
    close(projected.numbers.back(),value.numbers_per_recruit,1e-10);
    close(projected.years.back().spawning_biomass,value.spawning_biomass_per_recruit,1e-10);
    close(projected.years.back().total_catch_biomass,value.total_yield_per_recruit,1e-10);
    close(pr::per_recruit(m,f,{2,4,8},mat,.25,.5).total_yield_per_recruit,2*value.total_yield_per_recruit);
    close(pr::spawning_potential_ratio(m,f,w,mat,.25,.5),pr::spawning_potential_ratio(m,f,w,mat,.25,1));
    auto curve=pr::spr_curve(m,{{0,.5,1},{.2,1,.5}},{.6,.4},{0,.1,.5,1},w,mat,.25,.5);
    check(curve.spr.front()==1 && std::is_sorted(curve.spr.rbegin(),curve.spr.rend()));
    const std::vector<std::function<void()>> invalid={
        []{pr::per_recruit({},{},{},{});},[]{pr::per_recruit({.2},{{0,0}},{1},{1});},[]{pr::per_recruit({.2},{{-1}},{1},{1});},
        []{pr::per_recruit({.2},{},{-1},{1});},[]{pr::per_recruit({.2},{},{1},{2});},[]{pr::per_recruit({.2},{},{1},{1},1.1);},
        []{pr::per_recruit({.2},{},{1},{1},0,1.1);},[]{pr::per_recruit({0},{},{1},{0});},
        []{pr::spawning_potential_ratio({0},{{.2}},{1},{1});},[]{pr::spawning_potential_ratio({.2},{},{1},{0});},
        []{pr::spawning_potential_ratio({.2},{},{1},{1},0,0);},[]{pr::spr_curve({.2},{{1}},{.5},{0,1},{1},{1});},
        []{pr::spr_curve({.2},{{1}},{-1},{0,1},{1},{1});},[]{pr::spr_curve({.2},{{1}},{1},{},{1},{1});},
        []{pr::spr_curve({.2},{{1}},{1},{-1},{1},{1});},[]{pr::solve_spr_target({.2},{{1}},{1},{2},{1},0);},
        []{pr::solve_spr_target({.2},{{1}},{1},{2},{1},1.1);},[]{pr::solve_spr_target({.2},{{1}},{1},{2},{1},.4,0,0);},
        []{pr::solve_spr_target({.2},{{1}},{1},{2},{1},.4,-1,10);},
        []{pr::solve_spr_target({.2},{{1}},{1},{2},{1},.4,0,10,0,1,true,0);},
        []{pr::solve_spr_target({.2},{{1}},{1},{2},{1},.4,0,10,0,1,true,1);},
        []{pr::solve_spr_target({.2},{{1}},{1},{2},{1},.4,0,10,0,1,true,1e-10,0);},
        []{pr::solve_spr_target({.2},{{1}},{1},{2},{1},.4,0,10,0,1,true,1e-10,1e-10,0);}
    };
    for(const auto& fn:invalid){bool rejected=false;try{fn();}catch(const std::invalid_argument&){rejected=true;}check(rejected);}
    std::cout<<"Per-recruit summaries, equilibrium limits, SPR curves and target cases passed\n";
}
