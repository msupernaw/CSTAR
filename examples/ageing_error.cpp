// From root: c++ -std=c++17 -Ipackages/cpp/include examples/ageing_error.cpp -o build/ageing_error_example
// Ageing error and observed-bin aggregation; lengths cm, biomass grams, annual rates.
#include <cstar/ageing_error.hpp>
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
 using namespace cstar::population;namespace obs=cstar::observations;namespace ae=cstar::ageing_error;
 Vector weights,maturity;Matrix selectivity(2);
 for(int a=1;a<=6;++a){
  weights.push_back(cstar::life_history::length_weight(cstar::growth::von_bertalanffy(80,.2,0,a),.01,3));
  maturity.push_back(cstar::life_history::maturity_logistic95(a,3,5));
  selectivity[0].push_back(cstar::selectivity::selectivity_logistic95(a,2,4));
  selectivity[1].push_back(cstar::selectivity::selectivity_double_normal(a,4,1.5,2));
 }
 auto fishing=fishing_mortality_at_age({.15,.1},selectivity);Vector numbers={1000,800,600,400,200,100},natural(6,.2);
 std::ifstream in("examples/data/observation_draws.csv");if(!in)return 1;std::string line;std::getline(in,line);
 double inf=std::numeric_limits<double>::infinity();Vector means,sds;
 for(int a=1;a<=6;++a){means.push_back(a-.15);sds.push_back(.35+.07*a);}
 auto error=ae::ageing_error_normal(means,sds,{-inf,1.5,2.5,3.5,4.5,5.5,inf});
 Matrix aggregation={{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1},{0,0,0,1},{0,0,0,1}};
 auto combined=ae::compose_ageing_error(error,aggregation);
 std::cout<<std::setprecision(17)<<"year,predicted_4plus,observed_4plus,multinomial_nll,dm_nll_observed_scale\n";
 while(std::getline(in,line)){
  auto row=split(line,',');auto step=annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5);
  auto survey=obs::survey_index(numbers,step.total_mortality,selectivity[0],weights,.5,.01,"biomass");
  auto vulnerable=survey.vulnerable_numbers_at_age,p=ae::observed_age_composition(vulnerable,combined);
  auto mapped=ae::apply_ageing_error(vulnerable,combined),sequential=ae::apply_ageing_error(ae::apply_ageing_error(vulnerable,error),aggregation);
  if(std::abs(std::accumulate(mapped.begin(),mapped.end(),0.0)-std::accumulate(vulnerable.begin(),vulnerable.end(),0.0))>1e-8)return 1;
  for(std::size_t a=0;a<4;++a)if(std::abs(mapped[a]-sequential[a])>1e-9)return 1;
  Vector counts(4,0);
  for(const auto& value:split(row[3],'|')){double u=std::stod(value),cdf=0;for(std::size_t a=0;a<4;++a){cdf+=p[a];if(u<cdf||a==3){counts[a]+=1;break;}}}
  double score=obs::multinomial_nll(counts,p);
  // Alternative DM on observed bins, not the push-forward of a latent DM.
  double dm=cstar::overdispersion::dirichlet_multinomial_nll(counts,p,10);
  if(std::accumulate(counts.begin(),counts.end(),0.0)!=200||!std::isfinite(score)||!std::isfinite(dm))return 1;
  std::cout<<row[0]<<','<<p.back()<<','<<counts.back()/200<<','<<score<<','<<dm<<'\n';numbers=step.numbers_next;
 }
}
