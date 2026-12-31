#include <cstar/overdispersion.hpp>
namespace dm=cstar::overdispersion;
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <iostream>
#include <map>
#include <functional>
namespace obs=cstar::observations;
using Vector=obs::Vector;
void check(bool x){if(!x)throw std::runtime_error("Observation check failed");}
void close(double a,double e,double tol=1e-10){check(!std::isnan(a));check(std::isinf(e) ? a==e : std::isfinite(a)&&std::abs(a-e)<=tol+1e-12*std::abs(e));}
void close(const Vector&a,const Vector&e,double tol=1e-10){check(a.size()==e.size());for(std::size_t i=0;i<a.size();++i)close(a[i],e[i],tol);}
void error(const std::function<void()>& f){bool caught=false;try{f();}catch(const std::invalid_argument&){caught=true;}check(caught);}
std::vector<std::string> split(const std::string& text,char d){std::vector<std::string> r;std::string c;std::istringstream s(text);while(std::getline(s,c,d))r.push_back(c);return r;}
Vector vector(std::string text){if(text.empty() || text=="~")return {};std::replace(text.begin(),text.end(),';','|');Vector r;for(const auto& x:split(text,'|'))r.push_back(std::strtod(x.c_str(),nullptr));return r;}
double number(const std::string& x){return std::strtod(x.c_str(),nullptr);}
std::vector<std::vector<std::string>> rows(const std::string& root,const std::string& file){std::ifstream input(root+"/"+file);check(input.good());std::string line;std::getline(input,line);std::vector<std::vector<std::string>> r;while(std::getline(input,line))r.push_back(split(line,','));return r;}

std::map<std::string,Vector> fields(const dm::DirichletMultinomialResiduals&r){return {
 {"sample_size",{r.sample_size}},{"concentration",{r.concentration}},{"variance_inflation",{r.variance_inflation}},{"effective_sample_size",{r.effective_sample_size}},
 {"probabilities",r.probabilities},{"observed_proportions",r.observed_proportions},{"expected_counts",r.expected_counts},{"count_variances",r.count_variances},{"raw_residuals",r.raw_residuals},{"standardized_residuals",r.standardized_residuals}};}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,dm::DirichletMultinomialResiduals> results;
 for(const auto&r:rows(root,"dirichlet_multinomial_cases.csv")){
  auto c=vector(r[1]),p=vector(r[2]);double t=number(r[3]);
  if(r[4]=="error")error([&](){dm::dirichlet_multinomial_nll(c,p,t);});else {double e=number(r[4]);close(dm::dirichlet_multinomial_nll(c,p,t),e,e>0&&e<1e-100 ? 1e-323 : 1e-7);}
  if(r[5]=="yes")results.emplace(r[0],dm::dirichlet_multinomial_residuals(c,p,t));else error([&](){dm::dirichlet_multinomial_residuals(c,p,t);});
 }
 for(const auto&r:rows(root,"dirichlet_multinomial_expected.csv"))close(fields(results.at(r[0])).at(r[1]),vector(r[2]));
 for(const auto&r:rows(root,"dirichlet_multinomial_ess.csv")){
  auto f=[&](){return dm::dirichlet_multinomial_effective_sample_size(number(r[0]),number(r[1]));};
  if(r[2]=="error")error([&](){f();});else close(f(),number(r[2]));
 }
 Vector c={2,3,5},p={.2,.3,.5};
 for(double t:{.001,.1,1.,10.,1e4,1e12,1e308}){
  close(dm::dirichlet_multinomial_nll(c,p,t),dm::dirichlet_multinomial_nll({5,3,2},{.5,.3,.2},t));
  auto d=dm::dirichlet_multinomial_residuals(c,p,t);check(d.effective_sample_size>=1&&d.effective_sample_size<=10);
  for(std::size_t i=0;i<3;++i)close(d.count_variances[i],10*p[i]*(1-p[i])*d.variance_inflation);
 }
 close(dm::dirichlet_multinomial_nll(c,p,1e12),obs::multinomial_nll(c,p),1e-9);
 for(double t:{.1,2.,20.}){
  double total=0,probability=0;
  for(int a=0;a<=5;++a)for(int b=0;b<=5-a;++b)probability+=std::exp(-dm::dirichlet_multinomial_nll({double(a),double(b),double(5-a-b)},p,t));
  close(probability,1);
  for(int a=0;a<=3;++a)total+=std::exp(-dm::dirichlet_multinomial_nll({double(a),double(3-a),2},p,t));
  close(total,std::exp(-dm::dirichlet_multinomial_nll({3,2},{.5,.5},t)));
 }
 std::cout<<"Dirichlet-multinomial references and properties passed\n";
}
