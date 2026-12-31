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
std::map<std::string,Vector> fields(const prof::ProfileInterval&p){std::map<std::string,Vector> f={{"cutoff",{p.cutoff}},{"complete",{double(p.complete)}},{"sampled_components",{double(p.sampled_components)}}};if(p.lower)f["lower"]={*p.lower};if(p.upper)f["upper"]={*p.upper};if(p.lower_bracket)f["lower_bracket"]=*p.lower_bracket;if(p.upper_bracket)f["upper_bracket"]=*p.upper_bracket;return f;}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,prof::LikelihoodProfile> profiles;std::map<std::string,prof::ProfileInterval> intervals;
 for(const auto&r:rows(root,"profiling_cases.csv")){auto f=[&](){return prof::likelihood_profile(vector(r[1]),vector(r[2]),flags(r[3]),number(r[4]),number(r[5]),number(r[6]));};if(r[8]=="error")error([&](){f();});else{auto p=f();check(p.status==r[8]);profiles.emplace(r[0],p);auto v=prof::profile_likelihood_interval(p,number(r[7]));check(fields(v.profile)==fields(p));intervals.emplace(r[0],v);}}
 for(const auto&r:rows(root,"profiling_profile_expected.csv")){const auto&p=profiles.at(r[0]);if(r[1]=="status")check(p.status==r[2]);else close(fields(p).at(r[1]),expected(r[2]));}
 for(const auto&r:rows(root,"profiling_interval_expected.csv")){const auto&p=intervals.at(r[0]);if(r[1]=="status")check(p.status==r[2]);else if(r[1]=="lower_status")check(p.lower_status==r[2]);else if(r[1]=="upper_status")check(p.upper_status==r[2]);else if(r[2]=="~")check(fields(p).count(r[1])==0);else close(fields(p).at(r[1]),expected(r[2]));}
 Vector grid={-1,0,.5,1,1.5,2,3},cost;
 for(double x:grid){double eta=2-(x-1)/3,v=7+(4*std::pow(x-1,2)+2*(x-1)*(eta-2)+3*std::pow(eta-2,2))/2;cost.push_back(v);check(v<=7+2*std::pow(x-1,2)+1e-12);close((x-1)+3*(eta-2),0);}
 auto p=prof::likelihood_profile(grid,cost,std::vector<bool>(grid.size(),true),1,7),shifted=p;auto v=prof::profile_likelihood_interval(p,11.0/24);close(*v.lower,.5);close(*v.upper,1.5);
 for(double&x:shifted.nll)x+=1000;shifted.reference_nll+=1000;auto s=prof::profile_likelihood_interval(shifted,11.0/24);close(*s.lower,*v.lower);close(*s.upper,*v.upper);
 p.delta_nll=Vector(grid.size(),999);p.status="fake";close(*prof::profile_likelihood_interval(p,11.0/24).lower,.5);v.profile.grid[0]=-999;check(grid[0]==-1&&p.grid[0]==-1);
 for(double cutoff:{0.,-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})error([&](){prof::profile_likelihood_interval(p,cutoff);});
 std::cout<<"Profile references and interval contracts passed\n";
}
