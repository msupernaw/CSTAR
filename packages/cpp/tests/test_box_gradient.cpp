#include <cstar/fit_diagnostics.hpp>
namespace fd=cstar::fit_diagnostics;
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

std::vector<bool> flags(const std::string&s){std::vector<bool> r;if(s=="~")return r;for(const auto&v:split(s,'|'))r.push_back(v=="true");return r;}
Vector bits(const std::vector<bool>&a){Vector v;for(bool x:a)v.push_back(x);return v;}
Vector expected(const std::string&s){if(s.find("true")!=std::string::npos||s.find("false")!=std::string::npos)return bits(flags(s));return vector(s);}
std::map<std::string,Vector> fields(const fd::BoxGradientDiagnostics&r){return {
 {"parameters",r.parameters},{"gradient",r.gradient},{"lower",r.lower},{"upper",r.upper},
 {"active_lower",bits(r.active_lower)},{"active_upper",bits(r.active_upper)},{"fixed",bits(r.fixed)},
 {"kkt_gradient",r.kkt_gradient},{"gradient_inf_norm",{r.gradient_inf_norm}},{"kkt_inf_norm",{r.kkt_inf_norm}},
 {"gradient_tolerance",{r.gradient_tolerance}},{"stationary",{double(r.stationary)}}};}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,fd::BoxGradientDiagnostics> results;
 for(const auto&r:rows(root,"box_gradient_cases.csv")){
  auto f=[&](){return fd::box_gradient_diagnostics(vector(r[1]),vector(r[2]),vector(r[3]),vector(r[4]),number(r[5]));};
  if(r[6]=="error")error([&](){f();});else results.emplace(r[0],f());
 }
 for(const auto&r:rows(root,"box_gradient_expected.csv"))check(fields(results.at(r[0])).at(r[1])==expected(r[2]));
 for(double target:{-2.,0.,.25,.5,1.,3.})for(double x:{0.,.25,.5,.75,1.}){
  auto r=fd::box_gradient_diagnostics({x},{2*(x-target)},{0},{1},0);
  check(r.stationary==(x==std::clamp(target,0.,1.)));check(r.kkt_inf_norm<=r.gradient_inf_norm);
  if(!r.stationary){double next=x-std::copysign(1.,r.kkt_gradient[0])*1e-6;check(0<=next&&next<=1);check(std::pow(next-target,2)<std::pow(x-target,2));}
 }
 Vector p={0,1,2},g={2,-4,-4},lo={0,-2,2},hi={2,1,2};auto r=fd::box_gradient_diagnostics(p,g,lo,hi,0);
 check(r.stationary&&r.gradient_inf_norm==4);r.parameters[0]=99;r.gradient[0]=99;r.lower[0]=99;r.upper[0]=99;
 check(p==Vector({0,1,2})&&g==Vector({2,-4,-4})&&lo==Vector({0,-2,2})&&hi==Vector({2,1,2}));
 std::cout<<"Box gradient references and convex optimality checks passed\n";
}
