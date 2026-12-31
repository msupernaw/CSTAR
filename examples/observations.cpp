// From root: c++ -std=c++17 -Ipackages/cpp/include examples/observations.cpp -o build/observations_example
// Shared synthetic observations; lengths cm, biomass grams, annual rates.
#include <cstar/observations.hpp>
#include <cstar/life_history.hpp>
#include <cstar/selectivity.hpp>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <numeric>
std::vector<std::string> split(const std::string& s,char d){std::istringstream in(s);std::string v;std::vector<std::string> r;while(std::getline(in,v,d))r.push_back(v);return r;}
int main(){
 using namespace cstar::population;namespace obs=cstar::observations;
 Vector weights,maturity;Matrix selectivity(2);
 for(int a=1;a<=6;++a){
  weights.push_back(cstar::life_history::length_weight(cstar::growth::von_bertalanffy(80,.2,0,a),.01,3));
  maturity.push_back(cstar::life_history::maturity_logistic95(a,3,5));
  selectivity[0].push_back(cstar::selectivity::selectivity_logistic95(a,2,4));
  selectivity[1].push_back(cstar::selectivity::selectivity_double_normal(a,4,1.5,2));
 }
 auto fishing=fishing_mortality_at_age({.15,.1},selectivity);Vector numbers={1000,800,600,400,200,100},natural(6,.2);
 std::ifstream in("examples/data/observation_draws.csv");if(!in)return 1;std::string line;std::getline(in,line);
 std::cout<<std::setprecision(17)<<"year,predicted_index,observed_lognormal,normal_nll,lognormal_nll,multinomial_nll\n";
 while(std::getline(in,line)){
  auto row=split(line,',');auto step=annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5);
  auto survey=obs::survey_index(numbers,step.total_mortality,selectivity[0],weights,.5,.01,"biomass");
  double pred=survey.expected_index,zn=std::stod(row[1]),zl=std::stod(row[2]);auto p=obs::age_composition(survey.vulnerable_numbers_at_age);
  double on=pred+.1*pred*zn,ol=pred*std::exp(-.2*.2/2+.2*zl);Vector counts(6,0);
  for(const auto& value:split(row[3],'|')){double u=std::stod(value),cdf=0;for(std::size_t a=0;a<6;++a){cdf+=p[a];if(u<cdf||a==5){counts[a]+=1;break;}}}
  Vector scores={obs::normal_nll(on,pred,.1*pred),obs::lognormal_nll(ol,pred,.2),obs::multinomial_nll(counts,p)};
  if(std::accumulate(counts.begin(),counts.end(),0.0)!=200||!std::all_of(scores.begin(),scores.end(),[](double x){return std::isfinite(x);}))return 1;
  if(std::abs(obs::normal_residual(on,pred,.1*pred)-zn)>1e-12||std::abs(obs::lognormal_residual(ol,pred,.2)-zl)>1e-12||obs::multinomial_residuals(counts,p).sample_size!=200)return 1;
  std::cout<<row[0]<<','<<pred<<','<<ol;for(double x:scores)std::cout<<','<<x;std::cout<<'\n';numbers=step.numbers_next;
 }
}
