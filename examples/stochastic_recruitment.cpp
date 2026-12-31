// From root: c++ -std=c++17 -Ipackages/cpp/include examples/stochastic_recruitment.cpp -o build/stochastic_recruitment_example
// Supplied common innovations; recruitment enters at each next annual boundary.
#include <cstar/stochastic_recruitment.hpp>
#include <cstar/recruitment.hpp>
#include <cstar/life_history.hpp>
#include <cstar/selectivity.hpp>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
int main(int argc,char**argv){
 namespace sr=cstar::stochastic_recruitment;using namespace cstar::population;
 std::ifstream stream(argc>1 ? argv[1] : "examples/data/observation_draws.csv");if(!stream)return 1;std::string line;std::getline(stream,line);Vector z;
 while(std::getline(stream,line)){std::istringstream row(line);std::string value;std::getline(row,value,',');std::getline(row,value,',');z.push_back(std::stod(value));}
 if(z.size()!=5)return 1;Vector baseline(z.size(),cstar::recruitment::constant_recruitment(500));
 auto ar=sr::stochastic_recruitment(baseline,z,.3,.6),independent=sr::stochastic_recruitment(baseline,z,.3);
 auto d=sr::recruitment_deviation_diagnostics(ar.path.deviations,.3,.6);
 for(std::size_t i=0;i<z.size();++i)if(std::abs(z[i]-d.path.standardized_innovations[i])>1e-12)return 1;
 auto objective=cstar::estimation::assemble_objective({"recruitment_process"},{d.total_nll});if(!std::isfinite(objective.total))return 1;
 Vector weights,maturity;Matrix selection(2);
 for(int a=1;a<=6;++a){
  weights.push_back(cstar::life_history::length_weight(cstar::growth::von_bertalanffy(80,.2,0,a),.01,3));maturity.push_back(cstar::life_history::maturity_logistic95(a,3,5));
  selection[0].push_back(cstar::selectivity::selectivity_logistic95(a,2,4));selection[1].push_back(cstar::selectivity::selectivity_double_normal(a,4,1.5,2));
 }
 auto fishing=fishing_mortality_at_age({.15,.1},selection);
 auto projection=project_population({1000,800,600,400,200,100},Vector(6,.2),fishing,weights,maturity,ar.recruitment,.25,.5);
 for(std::size_t i=0;i<projection.years.size();++i){
  const auto&step=projection.years[i];double next=0,surviving=0;
  for(std::size_t a=0;a<6;++a){double accounted=step.survivors[a]+step.natural_deaths[a];for(const auto&row:step.catch_numbers)accounted+=row[a];if(std::abs(accounted-step.numbers_at_start[a])>1e-9+1e-12*step.numbers_at_start[a])return 1;next+=step.numbers_next[a];surviving+=step.survivors[a];}
  if(std::abs(next+step.terminal_outflow-surviving-ar.recruitment[i])>1e-9||std::abs(step.numbers_next[0]-ar.recruitment[i])>1e-9)return 1;
 }
 std::cout<<std::setprecision(17)<<"boundary_year,independent_recruits,ar1_recruits,ar1_log_variance,process_nll\n";
 for(std::size_t i=0;i<z.size();++i)std::cout<<i+1<<','<<independent.recruitment[i]<<','<<ar.recruitment[i]<<','<<ar.path.marginal_variances[i]<<','<<d.nll_by_year[i]<<'\n';
 std::cout<<"recruitment_process="<<objective.total<<'\n';
}
