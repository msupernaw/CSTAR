// Standalone dependency-free binomial coverage study; build through packages/cpp.
#include <cstar/profiling.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <tuple>
namespace pr=cstar::profiling;
namespace obs=cstar::observations;
using Vector=obs::Vector;
using Rows=std::vector<std::vector<std::string>>;
void check(bool value,const std::string& message){if(!value)throw std::runtime_error(message);}
Rows rows(const std::string& root,const std::string& file){
 std::ifstream input(root+"/"+file);check(input.good(),"Missing coverage fixture: "+file);std::string line;std::getline(input,line);Rows result;
 while(std::getline(input,line)){std::istringstream stream(line);std::string cell;std::vector<std::string> row;while(std::getline(stream,cell,','))row.push_back(cell);result.push_back(row);}return result;
}
int main(int argc,char**argv){
 std::string root=argc>1 ? argv[1] : "tests/fixtures";
 using DataKey=std::pair<std::string,int>;
 std::map<DataKey,std::vector<std::string>> references;
 for(const auto&r:rows(root,"profile_coverage_intervals_expected.csv"))check(references.emplace(DataKey{r[0],std::stoi(r[1])},r).second,"Duplicate interval reference");
 std::map<DataKey,int> frequencies;
 for(const auto&r:rows(root,"profile_coverage_counts.csv"))check(frequencies.emplace(DataKey{r[0],std::stoi(r[1])},std::stoi(r[2])).second,"Duplicate frequency");
 std::map<std::pair<std::string,std::string>,double> expected;
 for(const auto&r:rows(root,"profile_coverage_expected.csv"))check(expected.emplace(std::make_pair(r[0],r[1]),std::stod(r[2])).second,"Duplicate summary reference");
 std::map<std::tuple<int,int,double,double>,Vector> cache;int callback_evaluations=0;std::cout<<std::setprecision(12);
 for(const auto&scenario:rows(root,"profile_coverage_scenarios.csv")){
  std::string name=scenario[0];int n=std::stoi(scenario[1]),replicates=std::stoi(scenario[3]);double p=std::stod(scenario[2]),cutoff=std::stod(scenario[5]),tolerance=std::stod(scenario[6]);
  int covered=0,total=0;Vector masses,inside_masses;
  for(int k=0;k<=n;++k){
   auto objective=[&](double value){return obs::multinomial_nll({double(k),double(n-k)},{value,1-value});};
   double mle=double(k)/n,baseline=objective(mle);auto key=std::make_tuple(n,k,cutoff,tolerance);
   if(cache.count(key)==0){
    double epsilon=std::ldexp(1.,-30);Vector grid={0,epsilon,mle,1-epsilon,1};std::sort(grid.begin(),grid.end());grid.erase(std::unique(grid.begin(),grid.end()),grid.end());
    Vector costs;for(double x:grid)costs.push_back(objective(x));
    auto profile=pr::likelihood_profile(grid,costs,std::vector<bool>(grid.size(),true),mle,baseline);
    auto refined=pr::refine_profile_interval(profile,[&](double x){return pr::ProfileRefit{objective(x),true};},cutoff,tolerance,100);
    check(refined.profile.usable&&refined.sampled_components==1&&refined.evaluations<=100,"Unusable adaptive coverage interval");Vector endpoints;
    for(int side:{0,1}){
     auto endpoint=side==0 ? refined.lower : refined.upper;
     if(!endpoint){
      double boundary=side==0 ? 0 : 1;auto status=side==0 ? refined.lower_status : refined.upper_status;
      check(status=="grid_limit"&&std::isfinite(objective(boundary))&&objective(boundary)-baseline<=cutoff,"Unsupported physical-bound endpoint");endpoint=boundary;
     }else{auto b=side==0 ? *refined.lower_bracket : *refined.upper_bracket;check(b[1]-b[0]<=tolerance,"Coverage bracket too wide");}
     endpoints.push_back(*endpoint);
    }
    cache.emplace(key,endpoints);callback_evaluations+=refined.evaluations;
   }
   const auto&bounds=cache.at(key);const auto&reference=references.at({name,k});
   check(std::abs(bounds[0]-std::stod(reference[2]))<=tolerance/2+1e-12&&std::abs(bounds[1]-std::stod(reference[3]))<=tolerance/2+1e-12,"Independent coverage root mismatch");
   double cost=objective(p),delta=cost-baseline;bool inside=bounds[0]<=p&&p<=bounds[1];
   check(inside==(delta<=cutoff)&&inside==(reference[4]=="true"),"Interval and exact LR membership disagree");
   check(std::abs(delta-std::stod(reference[5]))<1e-9&&std::abs(-cost-std::stod(reference[6]))<1e-9,"Independent likelihood reference mismatch");
   double mass=std::exp(-cost);masses.push_back(mass);if(inside)inside_masses.push_back(mass);
   int frequency=frequencies.at({name,k});check(frequency>=0,"Negative frequency");if(inside)covered+=frequency;total+=frequency;
  }
  check(total==replicates,"Coverage replicate accounting mismatch");double exact=obs::detail::sum(inside_masses),observed=double(covered)/replicates;
  std::map<std::string,double> values={{"covered_replicates",double(covered)},{"observed_coverage",observed},{"exact_coverage",exact},{"mc_standard_error",std::sqrt(exact*(1-exact)/replicates)},{"nominal_coverage",.95},{"probability_mass_sum",obs::detail::sum(masses)}};
  check(std::abs(values.at("probability_mass_sum")-1)<1e-12,"Binomial mass does not sum to one");
  for(const auto&value:values)check(std::abs(value.second-expected.at({name,value.first}))<1e-11,"Coverage summary reference mismatch");
  std::cout<<name<<": observed="<<observed<<", exact="<<exact<<", MC_SE="<<values.at("mc_standard_error")<<", nominal=0.95\n";
 }
 check(cache.size()==122,"Distinct interval accounting mismatch");std::cout<<"distinct intervals "<<cache.size()<<", callback evaluations "<<callback_evaluations<<'\n';
}
