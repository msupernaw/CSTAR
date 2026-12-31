#include <cstar/catch_inversion.hpp>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <iostream>
#include <map>
#include <functional>
namespace ci=cstar::catch_inversion;
using Vector=ci::Vector;using Matrix=ci::Matrix;
void check(bool x){if(!x)throw std::runtime_error("Catch inversion check failed");}
void close(double a,double e,double atol=1e-323){check(std::isfinite(a) && a>=0 && std::abs(a-e)<=atol+1e-12*std::abs(e));}
void close(const Vector& a,const Vector& e,double atol=1e-323){check(a.size()==e.size());for(std::size_t i=0;i<a.size();++i)close(a[i],e[i],atol);}
std::vector<std::string> split(const std::string& text,char d){std::vector<std::string> r;std::string c;std::istringstream s(text);while(std::getline(s,c,d))r.push_back(c);return r;}
Vector vector(std::string text){if(text.empty() || text=="~")return {};std::replace(text.begin(),text.end(),';','|');Vector r;for(const auto& x:split(text,'|'))r.push_back(std::strtod(x.c_str(),nullptr));return r;}
Matrix matrix(const std::string& text){Matrix r;for(const auto& row:split(text,';'))r.push_back(vector(row));return r;}
Vector flat(const Matrix& m){Vector r;for(const auto& row:m)r.insert(r.end(),row.begin(),row.end());return r;}
double number(const std::string& x){return std::strtod(x.c_str(),nullptr);}
std::vector<std::vector<std::string>> rows(const std::string& root,const std::string& file){std::ifstream input(root+"/"+file);check(input.good());std::string line;std::getline(input,line);std::vector<std::vector<std::string>> r;while(std::getline(input,line))r.push_back(split(line,','));return r;}
std::map<std::string,Vector> fields(const ci::CatchAtFishingLevel& r){return {
    {"fishing_level",{r.fishing_level}},{"dt",{r.dt}},{"numbers_at_start",r.numbers_at_start},{"fishing_mortality",flat(r.fishing_mortality)},
    {"total_mortality",r.total_mortality},{"survivors",r.survivors},{"natural_deaths",r.natural_deaths},
    {"catch_numbers",flat(r.catch_numbers)},{"catch_biomass",flat(r.catch_biomass)},{"fleet_catch_numbers",r.fleet_catch_numbers},
    {"fleet_catch_biomass",r.fleet_catch_biomass},{"total_catch_numbers",{r.total_catch_numbers}},{"total_catch_biomass",{r.total_catch_biomass}}};}
std::map<std::string,Vector> fields(const ci::CatchCurve& r){return {{"fishing_levels",r.fishing_levels},{"total_catch_numbers",r.total_catch_numbers},
    {"total_catch_biomass",r.total_catch_biomass},{"fleet_catch_numbers",flat(r.fleet_catch_numbers)},{"fleet_catch_biomass",flat(r.fleet_catch_biomass)}};}
int main(int argc,char** argv){
    if(argc!=2)return 1;std::string root=argv[1];std::map<std::string,ci::CatchAtFishingLevel> results;
    for(const auto& c:rows(root,"catch_forward_cases.csv")){
        auto n=vector(c[1]),m=vector(c[2]),shares=vector(c[4]),w=vector(c[5]);auto s=matrix(c[3]);
        auto v=ci::catch_at_fishing_level(n,m,s,shares,w,number(c[6]),number(c[7]));results.emplace(c[0],v);
        check(v.fishing_mortality.size()==s.size() && v.catch_numbers.size()==s.size() && v.catch_biomass.size()==s.size());
        for(std::size_t a=0;a<n.size();++a){double total=v.survivors[a]+v.natural_deaths[a];for(const auto& row:v.catch_numbers){check(row.size()==n.size());total+=row[a];}close(total,n[a],1e-12);}
        double count=0,mass=0;for(double x:v.fleet_catch_numbers)count+=x;for(double x:v.fleet_catch_biomass)mass+=x;
        close(count,v.total_catch_numbers,1e-12);close(mass,v.total_catch_biomass,1e-12);check(n==vector(c[1]) && s==matrix(c[3]));
    }
    for(const auto& c:rows(root,"catch_forward_expected.csv")){try{close(fields(results.at(c[0])).at(c[1]),vector(c[2]));}catch(...){std::cerr<<c[0]<<' '<<c[1]<<'\n';throw;}}
    std::map<std::string,ci::CatchCurve> curves;
    for(const auto& c:rows(root,"catch_curve_cases.csv")){
        auto n=vector(c[1]),m=vector(c[2]),shares=vector(c[4]),w=vector(c[5]),levels=vector(c[6]);auto s=matrix(c[3]);double dt=number(c[7]);
        auto v=ci::catch_curve(n,m,s,shares,w,levels,dt);curves.emplace(c[0],v);
        check(v.fishing_levels==levels && v.fleet_catch_numbers.size()==levels.size());std::vector<std::pair<double,double>> ordered;
        for(std::size_t i=0;i<levels.size();++i){auto f=ci::catch_at_fishing_level(n,m,s,shares,w,levels[i],dt);close(v.total_catch_numbers[i],f.total_catch_numbers);close(v.total_catch_biomass[i],f.total_catch_biomass);check(v.fleet_catch_numbers[i].size()==shares.size());ordered.emplace_back(levels[i],v.total_catch_numbers[i]);}
        std::sort(ordered.begin(),ordered.end());for(std::size_t i=1;i<ordered.size();++i)check(ordered[i].second>=ordered[i-1].second);
    }
    for(const auto& c:rows(root,"catch_curve_expected.csv"))close(fields(curves.at(c[0])).at(c[1]),vector(c[2]));
    for(const auto& c:rows(root,"catch_targets.csv")){
        auto n=vector(c[1]),m=vector(c[2]),shares=vector(c[4]),w=vector(c[5]);auto s=matrix(c[3]);
        double target=number(c[6]),lo=number(c[8]),hi=number(c[9]),dt=number(c[10]),atol=number(c[11]),rtol=number(c[12]);
        auto v=ci::solve_catch_target(n,m,s,shares,w,target,c[7],lo,hi,dt,atol,rtol,number(c[13]),std::stoi(c[14]));
        check(v.status==c[15] && v.converged==(c[15]=="converged"));check(std::abs(v.fishing_level-number(c[16]))<=2e-8);close(v.achieved_catch,number(c[17]),2e-7);
        check(v.residual==v.achieved_catch-target && v.residual_tolerance==atol+rtol*target && v.evaluations==2+v.iterations);
        check(lo<=v.lower && v.lower<=v.fishing_level && v.fishing_level<=v.upper && v.upper<=hi && v.catch_lower<=v.catch_upper+1e-10);
        if(std::stoi(c[18])>=0)check(v.iterations==std::stoi(c[18]));if(v.converged)check(std::abs(v.residual)<=v.residual_tolerance);
        Vector rates;for(double share:shares)rates.push_back(v.fishing_level*share);auto fishing=cstar::population::fishing_mortality_at_age(rates,s);double independent=0;
        for(std::size_t a=0;a<n.size();++a){Vector fs;for(const auto& row:fishing)fs.push_back(row[a]);double z=cstar::population::total_mortality(m[a],fs);
            for(const auto& row:fishing)independent+=c[7]=="numbers" ? cstar::population::baranov_catch_numbers(n[a],row[a],z,dt) : cstar::population::baranov_catch_biomass(n[a],w[a],row[a],z,dt);}
        close(v.achieved_catch,independent,1e-10);
    }
    Vector n={100,50},m={.2,.3},shares={.7,.3},w={1,3};Matrix s={{.2,1},{1,.5}};
    for(double f:{0.0,.01,.1,.7,2.0}){
        auto forward=ci::catch_at_fishing_level(n,m,s,shares,w,f);
        for(const std::string metric:{"numbers","biomass"}){double target=metric=="numbers" ? forward.total_catch_numbers : forward.total_catch_biomass;auto solved=ci::solve_catch_target(n,m,s,shares,w,target,metric,0,3);check(solved.converged && std::abs(solved.fishing_level-f)<=2e-8);}
        auto annual=cstar::population::annual_population_step(n,m,forward.fishing_mortality,w,{0,1},0);close(forward.total_catch_biomass,annual.total_catch_biomass);
        close(forward.total_catch_numbers,ci::catch_at_fishing_level(n,{.1,.15},s,shares,w,f/2,2).total_catch_numbers);
    }
    auto v=ci::catch_at_fishing_level(n,m,s,shares,w,.5);v.numbers_at_start[0]=999;v.fishing_mortality[0][0]=999;check(n==Vector({100,50}) && s==Matrix({{.2,1},{1,.5}}));
    const std::vector<std::function<void()>> invalid={
        []{ci::catch_at_fishing_level({},{},{},{},{},0);},[]{ci::catch_at_fishing_level({1},{0,0},{{1}},{1},{1},0);},
        []{ci::catch_at_fishing_level({1},{0},{{1,2}},{1},{1},0);},[]{ci::catch_at_fishing_level({1},{0},{{-1}},{1},{1},0);},
        []{ci::catch_at_fishing_level({1},{0},{{1}},{.5},{1},0);},[]{ci::catch_at_fishing_level({1},{0},{{1}},{-1},{1},0);},
        []{ci::catch_at_fishing_level({1},{0},{{1}},{1},{-1},0);},[]{ci::catch_at_fishing_level({1},{0},{{1}},{1},{1},-1);},
        []{ci::catch_at_fishing_level({1},{0},{{1}},{1},{1},0,-1);},[]{ci::catch_at_fishing_level({0},{1e308},{{1e308}},{1},{1},1e308);},
        []{ci::catch_at_fishing_level({1e308},{0},{{1}},{1},{1e308},1);},[]{ci::catch_curve({1},{0},{{1}},{1},{1},{});},
        []{ci::solve_catch_target({100},{.2},{{1}},{1},{2},-1);},[]{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"weight");},
        []{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",0,0);},[]{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",-1,10);},
        []{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",0,10,-1);},[]{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",0,10,1,-1);},
        []{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",0,10,1,1e-8,1);},[]{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",0,10,1,0,0);},
        []{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",0,10,1,1e-8,1e-10,0);},
        []{ci::solve_catch_target({100},{.2},{{1}},{1},{2},50,"numbers",0,10,1,1e-8,1e-10,1e-12,0);},
        []{ci::solve_catch_target({100},{.2},{{1}},{1},{2},1e308,"numbers",0,10,1,1e308,.9);}
    };
    for(const auto& fn:invalid){bool rejected=false;try{fn();}catch(const std::invalid_argument&){rejected=true;}check(rejected);}
    std::cout<<"Catch references, known-rate recovery and solver failure cases passed\n";
}
