#include <cstar/stochastic_recruitment.hpp>
namespace sr=cstar::stochastic_recruitment;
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

std::map<std::string,Vector> fields(const sr::DeviationPath&p){return {{"path.sigma",{p.sigma}},{"path.rho",{p.rho}},{"path.initial",{p.initial}},{"path.deviations",p.deviations},{"path.conditional_means",p.conditional_means},{"path.innovation_sds",p.innovation_sds},{"path.marginal_means",p.marginal_means},{"path.marginal_variances",p.marginal_variances},{"path.standardized_innovations",p.standardized_innovations}};}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,sr::StochasticRecruitment> results;
 for(const auto&r:rows(root,"stochastic_recruitment_paths.csv")){
  auto z=vector(r[1]),b=vector(r[6]);double s=number(r[2]),rho=number(r[3]),initial=number(r[5]);
  if(r[8]=="error"){error([&](){sr::recruitment_deviation_path(z,s,rho,r[4],initial);});error([&](){sr::stochastic_recruitment(b,z,s,rho,r[4],initial,r[7]);});}
  else {auto p=sr::recruitment_deviation_path(z,s,rho,r[4],initial);auto v=sr::stochastic_recruitment(b,z,s,rho,r[4],initial,r[7]);check(fields(p)==fields(v.path));results.emplace(r[0],v);}
 }
 for(const auto&r:rows(root,"stochastic_recruitment_path_expected.csv")){
  const auto&v=results.at(r[0]);
  if(r[1]=="path.initialization")check(v.path.initialization==r[2]);else if(r[1]=="parameterization")check(v.parameterization==r[2]);else {
   auto f=fields(v.path);f["baseline"]=v.baseline;f["recruitment"]=v.recruitment;
   close(f.at(r[1]),vector(r[2]),r[1]=="recruitment"||r[1]=="baseline"||r[1]=="path.innovation_sds"||r[1]=="path.marginal_variances" ? 1e-323 : 1e-12);
  }
 }
 std::map<std::string,sr::DeviationDiagnostics> diagnostics;
 for(const auto&r:rows(root,"stochastic_recruitment_nll.csv")){
  auto e=vector(r[1]);double s=number(r[2]),rho=number(r[3]),initial=number(r[5]);
  if(r[6]=="error"){error([&](){sr::recruitment_deviation_diagnostics(e,s,rho,r[4],initial);});error([&](){sr::recruitment_deviation_nll(e,s,rho,r[4],initial);});}
  else {auto v=sr::recruitment_deviation_diagnostics(e,s,rho,r[4],initial);close(v.total_nll,number(r[6]));close(sr::recruitment_deviation_nll(e,s,rho,r[4],initial),v.total_nll);diagnostics.emplace(r[0],v);}
 }
 for(const auto&r:rows(root,"stochastic_recruitment_nll_expected.csv")){
  const auto&v=diagnostics.at(r[0]);if(r[1]=="path.initialization")check(v.path.initialization==r[2]);else {
   auto f=fields(v.path);f["nll_by_year"]=v.nll_by_year;f["total_nll"]={v.total_nll};close(f.at(r[1]),vector(r[2]),r[1]=="path.innovation_sds"||r[1]=="path.marginal_variances" ? 1e-323 : 1e-10);
  }
 }
 for(const auto&r:rows(root,"stochastic_recruitment_scaling.csv")){
  auto f=[&](){return sr::apply_recruitment_deviations(vector(r[1]),vector(r[2]),vector(r[3]),vector(r[4]),r[5]);};
  if(r[6]=="error")error([&](){f();});else close(f(),vector(r[6]),1e-323);
 }
 Vector z={1,-.5,0,2,-1},b(5,500);double sigma=.3;
 for(double rho:{0.,.6,-.6})for(const std::string mode:{"stationary","conditional"}){
  double initial=mode=="conditional" ? .7 : 0;auto v=sr::stochastic_recruitment(b,z,sigma,rho,mode,initial);auto p=v.path;
  auto d=sr::recruitment_deviation_diagnostics(p.deviations,sigma,rho,mode,initial);close(d.path.standardized_innovations,z);
  double reference=0;for(std::size_t i=0;i<z.size();++i)reference+=obs::normal_nll(z[i],0,1)+std::log(p.innovation_sds[i]);close(d.total_nll,reference);
  auto median=sr::stochastic_recruitment(b,z,sigma,rho,mode,initial,"median").recruitment;auto larger=sr::stochastic_recruitment(Vector(5,50000),z,sigma,rho,mode,initial).recruitment;
  for(std::size_t i=0;i<z.size();++i){close(median[i],v.recruitment[i]*std::exp(p.marginal_variances[i]/2));close(larger[i],v.recruitment[i]*100);}
 }
 auto independent=sr::recruitment_deviation_path(z,sigma);for(std::size_t i=0;i<z.size();++i)close(independent.deviations[i],sigma*z[i]);
 check(sr::stochastic_recruitment(b,z,0,.6,"conditional",2).recruitment==b);
 close(sr::stochastic_recruitment(b,z,sigma,.6,"conditional",0).recruitment,sr::stochastic_recruitment(b,z,sigma,.6,"conditional",2).recruitment);
 auto copied=sr::stochastic_recruitment(b,z,sigma);copied.baseline[0]=999;copied.path.standardized_innovations[0]=999;check(b[0]==500&&z[0]==1&&sr::recruitment_deviation_path({1},1e-160).deviations[0]>0);
 error([&](){sr::stochastic_recruitment({500},z,sigma);});std::cout<<"Stochastic recruitment references and properties passed\n";
}
