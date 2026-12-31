#include <cstar/bootstrap.hpp>
namespace boot=cstar::bootstrap;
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
std::map<std::string,Vector> fields(const boot::BootstrapInterval&r){
 std::map<std::string,Vector> f={{"estimate",{r.estimate}},{"replicate_estimates",r.replicate_estimates},{"accepted",bits(r.accepted)},{"successful_estimates",r.successful_estimates},
 {"attempted",{double(r.attempted)}},{"successful",{double(r.successful)}},{"failed",{double(r.failed)}},{"confidence",{r.confidence}},{"usable",{double(r.usable)}}};
 for(const auto&p:std::vector<std::pair<std::string,std::optional<double>>>{{"bootstrap_mean",r.bootstrap_mean},{"bias",r.bias},{"standard_error",r.standard_error},{"bias_mc_standard_error",r.bias_mc_standard_error},{"lower",r.lower},{"upper",r.upper}})if(p.second)f[p.first]={*p.second};return f;
}
void compare(const Vector&a,const Vector&b){check(a.size()==b.size());for(std::size_t i=0;i<a.size();++i)check(std::isnan(b[i]) ? std::isnan(a[i]) : std::abs(a[i]-b[i])<=(b[i]==0 ? 1e-14 : 1e-11*std::abs(b[i])));}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,boot::BootstrapInterval> results;
 for(const auto&r:rows(root,"bootstrap_cases.csv")){auto f=[&](){return boot::bootstrap_interval(number(r[1]),vector(r[2]),flags(r[3]),number(r[4]),r[5]);};if(r[6]=="error")error([&](){f();});else{auto v=f();check(v.status==r[6]);results.emplace(r[0],v);}}
 for(const auto&r:rows(root,"bootstrap_expected.csv")){const auto&v=results.at(r[0]);if(r[1]=="status")check(v.status==r[2]);else if(r[1]=="method")check(v.method==r[2]);else if(r[2]=="~")check(fields(v).count(r[1])==0||fields(v).at(r[1]).empty());else compare(fields(v).at(r[1]),expected(r[2]));}
 Vector values={0,1,2,4,9};std::vector<bool> flags(5,true);
 for(const std::string method:{"percentile","basic"}){
  auto a=boot::bootstrap_interval(3,values,flags,.95,method);Vector reverse=values;std::reverse(reverse.begin(),reverse.end());auto b=boot::bootstrap_interval(3,reverse,flags,.95,method);
  for(const std::string field:{"bootstrap_mean","bias","standard_error","bias_mc_standard_error","lower","upper"})compare(fields(a).at(field),fields(b).at(field));
  Vector shifted=values,reflected=values;for(double&x:shifted)x+=7;for(double&x:reflected)x*= -2;
  auto t=boot::bootstrap_interval(10,shifted,flags,.95,method),r=boot::bootstrap_interval(-6,reflected,flags,.95,method);
  compare({*t.lower,*t.upper,*t.bias,*t.standard_error},{*a.lower+7,*a.upper+7,*a.bias,*a.standard_error});
  compare({*r.lower,*r.upper,*r.bias,*r.standard_error},{-2*(*a.upper),-2*(*a.lower),-2*(*a.bias),2*(*a.standard_error)});
  a.replicate_estimates[0]=999;a.successful_estimates[0]=999;a.accepted[0]=false;check(values==Vector({0,1,2,4,9})&&flags==std::vector<bool>(5,true));
 }
 std::cout<<"Bootstrap references and invariances passed\n";
}
