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

Vector expected(std::string s){if(s.find("true")!=std::string::npos||s.find("false")!=std::string::npos){Vector v;for(const auto&x:split(s,'|'))v.push_back(x=="true");return v;}return vector(s);}
Vector bits(const std::vector<bool>& b){Vector v;for(bool x:b)v.push_back(x);return v;}
std::map<std::string,Vector> fields(const fd::GradientCheck&r){return {{"analytic",r.analytic},{"numerical",r.numerical},{"absolute_errors",r.absolute_errors},{"tolerances",r.tolerances},{"scaled_errors",r.scaled_errors},{"absolute_tolerance",{r.absolute_tolerance}},{"relative_tolerance",{r.relative_tolerance}},{"passed",{double(r.passed)}}};}
std::map<std::string,Vector> fields(const fd::BoundDiagnostics&r){return {{"parameters",r.parameters},{"lower",r.lower},{"upper",r.upper},{"lower_distances",r.lower_distances},{"upper_distances",r.upper_distances},{"near_lower",bits(r.near_lower)},{"near_upper",bits(r.near_upper)},{"fixed",bits(r.fixed)},{"tolerance",{r.tolerance}},{"any_near_boundary",{double(r.any_near_boundary)}}};}
std::map<std::string,Vector> fields(const fd::FitResult&r){std::map<std::string,Vector> f={{"reported_objective",{r.reported_objective}},{"iterations",{double(r.iterations)}},{"evaluations",{double(r.evaluations)}},{"gradient_tolerance",{r.gradient_tolerance}},{"objective_tolerance",{r.objective_tolerance}},{"objective_consistent",{double(r.objective_consistent)}},{"gradient_available",{double(r.gradient_available)}},{"gradient_small",{double(r.gradient_small)}},{"diagnostics_passed",{double(r.diagnostics_passed)}},{"converged",{double(r.converged)}},{"objective_total",{r.objective.total}}};if(r.gradient)f["gradient"]=*r.gradient;if(r.gradient_inf_norm)f["gradient_inf_norm"]={*r.gradient_inf_norm};return f;}
std::function<double(const Vector&)> function(const std::string&kind){return [kind](const Vector&x){double v=0;if(kind=="infinite")return std::numeric_limits<double>::infinity();if(kind=="coupled")return std::pow(x[0]+2*x[1],2)+3*x[0];for(std::size_t i=0;i<x.size();++i)v+=kind=="quadratic" ? (i+1)*std::pow(x[i]-1,2) : kind=="cubic" ? x[i]*x[i]*x[i] : (i+1)*x[i];return v;};}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,fd::GradientCheck> gradients;
 for(const auto&r:rows(root,"fit_gradient_checks.csv")){auto f=[&](){return fd::check_gradient(vector(r[1]),vector(r[2]),number(r[3]),number(r[4]));};if(r[5]=="error")error([&](){f();});else gradients.emplace(r[0],f());}
 for(const auto&r:rows(root,"fit_gradient_expected.csv"))close(fields(gradients.at(r[0])).at(r[1]),expected(r[2]));
 std::map<std::string,fd::BoundDiagnostics> bounds;
 for(const auto&r:rows(root,"fit_bounds.csv")){auto f=[&](){return fd::parameter_bound_diagnostics(vector(r[1]),vector(r[2]),vector(r[3]),number(r[4]));};if(r[5]=="error")error([&](){f();});else bounds.emplace(r[0],f());}
 for(const auto&r:rows(root,"fit_bounds_expected.csv"))close(fields(bounds.at(r[0])).at(r[1]),expected(r[2]));
 for(const auto&r:rows(root,"fit_finite_differences.csv")){
  auto p=vector(r[2]);auto f=[&](){return fd::finite_difference_gradient(function(r[1]),p,number(r[3]));};if(r[4]=="error")error([&](){f();});else{auto v=f();close(v.objective,number(r[4]));close(v.gradient,vector(r[5]),1e-7);close(v.forward_steps,vector(r[6]),1e-15);close(v.backward_steps,vector(r[7]),1e-15);check(v.evaluations==int(2*p.size()+1));}
 }
 std::map<std::string,fd::FitResult> fits;
 for(const auto&r:rows(root,"fit_reports.csv")){
  auto obj=cstar::estimation::assemble_objective({"survey","ages"},vector(r[8]));std::optional<Vector> g=r[1]=="~" ? std::nullopt : std::optional<Vector>(vector(r[1]));
  auto f=[&](){return fd::make_fit_result({"q","midpoint"},{.02,3},{-3.9,0},obj,number(r[2]),g,"test/backend",r[3],"backend detail",number(r[4]),number(r[5]),number(r[6]),number(r[7]));};
  if(r[9]=="error")error([&](){f();});else {auto v=f();check(v.parameter_names==std::vector<std::string>({"q","midpoint"})&&v.optimizer=="test/backend"&&v.message=="backend detail");fits.emplace(r[0],v);}
 }
 for(const auto&r:rows(root,"fit_reports_expected.csv")){const auto&v=fits.at(r[0]);auto f=fields(v);if(r[1]=="backend_status")check(v.backend_status==r[2]);else if(r[2]=="~")check(f.count(r[1])==0);else close(f.at(r[1]),expected(r[2]));}
 Vector p={2,1};int count=0;auto v=fd::finite_difference_gradient([&](const Vector&x){++count;return x[0]*x[0]+x[1]*x[1];},p);close(v.gradient,{4,2},1e-7);check(count==5&&p==Vector({2,1}));
 bool caught=false;try{fd::finite_difference_gradient([](const Vector&)->double{throw std::runtime_error("callback");},{1});}catch(const std::runtime_error&){caught=true;}check(caught);
 auto obj=cstar::estimation::assemble_objective({"data"},{2});obj.total=999;Vector g={0,0};auto fit=fd::make_fit_result({"q","m"},{.02,3},{-3.9,0},obj,2,g,"backend","converged","ok",-1,10);check(fit.converged&&fit.objective.total==2&&obj.total==999);fit.gradient->at(0)=999;check(g[0]==0);
 std::cout<<"Fit diagnostic references and contracts passed\n";
}
