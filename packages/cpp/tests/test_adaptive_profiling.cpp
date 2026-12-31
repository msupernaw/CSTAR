#include <cstar/profiling.hpp>
namespace prof=cstar::profiling;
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
std::map<std::string,Vector> fields(const prof::LikelihoodProfile&p){return {{"grid",p.grid},{"nll",p.nll},{"accepted",bits(p.accepted)},{"valid",bits(p.valid)},{"delta_nll",p.delta_nll},{"reference_parameter",{p.reference_parameter}},{"reference_nll",{p.reference_nll}},{"nll_tolerance",{p.nll_tolerance}},{"usable",{double(p.usable)}},{"failed_points",{double(p.failed_points)}},{"accepted_points",{double(p.accepted_points)}}};}
std::map<std::string,Vector> fields(const prof::RefinedProfileInterval&r){return {
 {"cutoff",{r.cutoff}},{"parameter_tolerance",{r.parameter_tolerance}},{"max_evaluations",{double(r.max_evaluations)}},
 {"evaluations",{double(r.evaluations)}},{"lower_evaluations",{double(r.lower_evaluations)}},{"upper_evaluations",{double(r.upper_evaluations)}},
 {"complete",{double(r.complete)}},{"sampled_components",{double(r.sampled_components)}}};}
prof::ProfileRefit sample(const std::string&mode,double x){
 if(mode=="plateau")return {std::abs(x)<=1 ? std::abs(x) : std::abs(x)<=2 ? 1 : std::abs(x)-1,true};
 if((mode=="better_lower"&&x==-1)||(mode=="better_upper"&&x==1))return {-1,true};
 if(mode=="infinite_lower"&&x==-1)return {std::numeric_limits<double>::infinity(),true};
 if(mode=="roundoff_lower"&&x==-1)return {-5e-9,true};
 bool accepted=!((mode=="reject_lower"&&x==-1)||(mode=="reject_upper"&&x==1)||(mode=="reject_later_upper"&&x==.75));
 return {x*x-(mode=="negative_offset" ? 100 : 0),accepted};
}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,prof::RefinedProfileInterval> results;std::map<std::string,Vector> traces;
 for(const auto&r:rows(root,"adaptive_profiling_cases.csv")){
  auto p=prof::likelihood_profile(vector(r[2]),vector(r[3]),flags(r[4]),number(r[5]),number(r[6]),number(r[7]));Vector trace;
  auto refit=[&](double x){trace.push_back(x);return sample(r[1],x);};
  auto f=[&](){return prof::refine_profile_interval(p,refit,number(r[8]),number(r[9]),number(r[10]));};
  if(r[11]=="error"){error([&](){f();});check(trace.empty());}
  else{auto value=f();check(value.status==r[11]);check(value.evaluations==static_cast<int>(trace.size()));check(std::set<double>(trace.begin(),trace.end()).size()==trace.size());results.emplace(r[0],value);traces.emplace(r[0],trace);}
 }
 for(const auto&r:rows(root,"adaptive_profiling_expected.csv")){
  const auto&v=results.at(r[0]);const auto&field=r[1];const auto&e=r[2];
  if(field=="callback_parameters")check(traces.at(r[0])==vector(e));
  else if(field=="profile.status")check(v.profile.status==e);
  else if(field.rfind("profile.",0)==0)check(fields(v.profile).at(field.substr(8))==expected(e));
  else if(field=="status")check(v.status==e);
  else if(field=="lower_status")check(v.lower_status==e);
  else if(field=="upper_status")check(v.upper_status==e);
  else if(field=="lower"||field=="upper"){
   auto value=field=="lower" ? v.lower : v.upper;if(e=="~")check(!value);else check(value&&*value==number(e));
  }else if(field=="lower_bracket"||field=="upper_bracket"){
   auto value=field=="lower_bracket" ? v.lower_bracket : v.upper_bracket;if(e=="~")check(!value);else check(value&&*value==vector(e));
  }else check(fields(v).at(field)==expected(e));
 }
 auto p=prof::likelihood_profile({-2,0,2},{4,0,4},{true,true,true},0,0);
 auto refit=[](double x){return prof::ProfileRefit{x*x,true};};auto value=prof::refine_profile_interval(p,refit,.5,1e-9,100);
 check(value.complete&&value.evaluations<=100);
 for(int side:{0,1}){auto b=side==0 ? *value.lower_bracket : *value.upper_bracket;double x=side==0 ? *value.lower : *value.upper,root_value=side==0 ? -std::sqrt(.5) : std::sqrt(.5);check(b[0]<=root_value&&root_value<=b[1]);check(b[1]-b[0]<=1e-9);check(std::abs(x-root_value)<=.5e-9);}
 value.profile.grid[0]=-999;check(p.grid==Vector({-2,0,2}));p.status="fake";p.delta_nll=Vector(3,999);
 check(prof::refine_profile_interval(p,refit,.5,.125,100).complete);
 for(double bad:{std::numeric_limits<double>::quiet_NaN(),-std::numeric_limits<double>::infinity()})error([&](){prof::refine_profile_interval(p,[&](double){return prof::ProfileRefit{bad,false};});});
 error([&](){prof::refine_profile_interval(p,std::function<prof::ProfileRefit(double)>{});});
 auto throwing=[](double)->prof::ProfileRefit{throw std::runtime_error("callback failed");};bool propagated=false;
 try{prof::refine_profile_interval(p,throwing);}catch(const std::runtime_error&e){propagated=std::string(e.what())=="callback failed";}check(propagated);
 auto q=prof::likelihood_profile({1,std::nextafter(1.,2.)},{0,4},{true,true},1,0);auto precision=prof::refine_profile_interval(q,throwing,.5,1e-20,100);
 check(precision.upper_status=="precision_limit"&&precision.evaluations==0);
 auto huge=prof::likelihood_profile({-1.7e308,-1e308,1e308},{.49,0,4},{true,true,true},-1e308,0);
 auto h=prof::refine_profile_interval(huge,[](double x){return prof::ProfileRefit{std::pow(x/1e308+1,2),true};},.5,1.1e308,2);
 check(h.upper&&*h.upper==-5e307&&h.evaluations==1);
 std::cout<<"Adaptive profile references, accuracy, callbacks and limits passed\n";
}
