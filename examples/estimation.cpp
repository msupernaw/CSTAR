// From root: c++ -std=c++17 -Ipackages/cpp/include examples/estimation.cpp -o build/estimation_example
// Noiseless recovery, not a general optimizer API or uncertainty analysis.
#include <cstar/estimation.hpp>
#include <cstar/ageing_error.hpp>
#include <cstar/selectivity.hpp>
#include <fstream>
#include <sstream>
#include <functional>
#include <iostream>
#include <iomanip>
double golden(const std::function<double(double)>& f,double lo,double hi){
 double ratio=(std::sqrt(5.0)-1)/2,c=hi-ratio*(hi-lo),d=lo+ratio*(hi-lo),fc=f(c),fd=f(d);
 for(int i=0;i<64;++i){
  if(fc<fd){hi=d;d=c;fd=fc;c=hi-ratio*(hi-lo);fc=f(c);}else{lo=c;c=d;fc=fd;d=lo+ratio*(hi-lo);fd=f(d);}
 }
 return (lo+hi)/2;
}
int main(int argc,char**argv){
 namespace est=cstar::estimation;namespace obs=cstar::observations;namespace ae=cstar::ageing_error;
 std::ifstream stream(argc>1 ? argv[1] : "tests/fixtures/estimation_recovery.csv");if(!stream)return 1;
 std::string line;std::getline(stream,line);std::getline(stream,line);std::istringstream row(line);std::vector<double> data;
 while(std::getline(row,line,','))data.push_back(std::stod(line));if(data.size()!=6)return 1;
 double qtrue=data[0],mtrue=data[1],observed=data[2],sd=data[3];obs::Vector counts={data[4],data[5]};int evaluations=0;
 auto objective=[&](double uq,double um){
  ++evaluations;double q=est::positive_transform(uq),midpoint=est::bounded_transform(um,.5,5.5);obs::Vector selection;
  for(double a:{2.,4.})selection.push_back(cstar::selectivity::selectivity_logistic(a,midpoint,std::log(3.0)));
  auto survey=obs::survey_index({100,100},{.2,.2},selection,{1,1},.5,q);
  auto p=ae::observed_age_composition(survey.vulnerable_numbers_at_age,{{.9,.1},{.1,.9}});
  // MLE reparameterization: no parameter-transform Jacobian is added.
  return est::assemble_objective({"survey_index","age_composition"},{obs::normal_nll(observed,survey.expected_index,sd),obs::multinomial_nll(counts,p)});
 };
 auto fit_q=[&](double um){return golden([&](double uq){return objective(uq,um).total;},std::log(.001),std::log(.2));};
 double um=golden([&](double u){return objective(fit_q(u),u).total;},-4,4),uq=fit_q(um);
 double q=est::positive_transform(uq),midpoint=est::bounded_transform(um,.5,5.5);auto answer=objective(uq,um);
 auto known=objective(est::inverse_positive_transform(qtrue),est::inverse_bounded_transform(mtrue,.5,5.5));
 if(std::abs(q-qtrue)>=1e-7||std::abs(midpoint-mtrue)>=1e-5||std::abs(answer.total-known.total)>=1e-9)return 1;
 if(objective(uq+.1,um).total<=answer.total||objective(uq,um+.1).total<=answer.total)return 1;
 std::cout<<std::setprecision(17)<<"catchability="<<q<<", midpoint="<<midpoint<<", evaluations="<<evaluations<<", total="<<answer.total<<'\n';
 for(std::size_t i=0;i<answer.names.size();++i)std::cout<<answer.names[i]<<'='<<answer.contributions[i]<<'\n';
}
