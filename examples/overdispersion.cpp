// From root: c++ -std=c++17 -Ipackages/cpp/include examples/overdispersion.cpp -o build/overdispersion_example
// Polya urn overdispersed compositions; lengths cm, biomass grams, annual rates.
#include <cstar/overdispersion.hpp>
#include <cstar/life_history.hpp>
#include <cstar/selectivity.hpp>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <numeric>
std::vector<std::string> split(const std::string& s,char d){std::istringstream in(s);std::string v;std::vector<std::string> r;while(std::getline(in,v,d))r.push_back(v);return r;}
int main(){
 using namespace cstar::population;namespace obs=cstar::observations;namespace dm=cstar::overdispersion;
 Vector weights,maturity;Matrix selectivity(2);
 for(int a=1;a<=6;++a){
  weights.push_back(cstar::life_history::length_weight(cstar::growth::von_bertalanffy(80,.2,0,a),.01,3));
  maturity.push_back(cstar::life_history::maturity_logistic95(a,3,5));
  selectivity[0].push_back(cstar::selectivity::selectivity_logistic95(a,2,4));
  selectivity[1].push_back(cstar::selectivity::selectivity_double_normal(a,4,1.5,2));
 }
 auto fishing=fishing_mortality_at_age({.15,.1},selectivity);Vector numbers={1000,800,600,400,200,100},natural(6,.2);
 std::ifstream in("examples/data/observation_draws.csv");if(!in)return 1;std::string line;std::getline(in,line);
 double theta=10;
 std::cout<<std::setprecision(17)<<"year,dm_nll,multinomial_nll,effective_sample_size,variance_inflation\n";
 while(std::getline(in,line)){
  auto row=split(line,',');auto step=annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5);
  auto survey=obs::survey_index(numbers,step.total_mortality,selectivity[0],weights,.5,.01,"biomass");
  auto p=obs::age_composition(survey.vulnerable_numbers_at_age);Vector counts(6,0);int j=0;
  // Polya urn reinforcement gives a DM(theta*p) composition.
  for(const auto& value:split(row[3],'|')){
   double u=std::stod(value),cdf=0;
   for(std::size_t a=0;a<6;++a){cdf+=(theta*p[a]+counts[a])/(theta+j);if(u<cdf||a==5){counts[a]+=1;break;}}
   ++j;
  }
  double nll=dm::dirichlet_multinomial_nll(counts,p,theta);auto d=dm::dirichlet_multinomial_residuals(counts,p,theta);
  if(std::accumulate(counts.begin(),counts.end(),0.0)!=200||!std::isfinite(nll)||std::abs(d.effective_sample_size-200.0*11/210)>1e-12)return 1;
  if(!std::all_of(d.standardized_residuals.begin(),d.standardized_residuals.end(),[](double x){return std::isfinite(x);}))return 1;
  std::cout<<row[0]<<','<<nll<<','<<obs::multinomial_nll(counts,p)<<','<<d.effective_sample_size<<','<<d.variance_inflation<<'\n';numbers=step.numbers_next;
 }
}
