// Optional NLopt adapter. See examples/optimizers/README.md.
#include <cstar/uncertainty.hpp>
#include <cstar/profiling.hpp>
#include <map>
#include <cstar/ageing_error.hpp>
#include <cstar/selectivity.hpp>
#include <nlopt.hpp>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
namespace fd=cstar::fit_diagnostics;namespace est=cstar::estimation;namespace obs=cstar::observations;
using Vector=obs::Vector;
std::vector<Vector> read(const std::string&path){std::ifstream in(path);if(!in)throw std::runtime_error("Missing fixture: "+path);std::string line;std::getline(in,line);std::vector<Vector> result;while(std::getline(in,line)){std::istringstream stream(line);std::string value;Vector row;while(std::getline(stream,value,','))row.push_back(std::stod(value));result.push_back(row);}return result;}
struct Model {
 std::vector<Vector> data;
 Vector physical(const Vector&u)const{return {est::positive_transform(u[0]),est::bounded_transform(u[1],.5,5.5),est::positive_transform(u[2])};}
 est::Objective objective(const Vector&u)const{
  auto p=physical(u);double q=p[0],m=p[1],mort=p[2];Vector selection;for(double a:{2.,4.})selection.push_back(cstar::selectivity::selectivity_logistic(a,m,std::log(3.0)));
  std::vector<std::string> labels;Vector terms;
  for(std::size_t i=0;i<data.size();++i){const auto&r=data[i];auto survey=obs::survey_index({100,100},{mort,mort},selection,{1,1},r[1],q);auto probs=cstar::ageing_error::observed_age_composition(survey.vulnerable_numbers_at_age,{{.9,.1},{.1,.9}});
   labels.push_back("index_"+std::to_string(i+1));labels.push_back("ages_"+std::to_string(i+1));terms.push_back(obs::normal_nll(r[2],survey.expected_index,r[3]));terms.push_back(obs::multinomial_nll({r[4],r[5]},probs));}
  return est::assemble_objective(labels,terms);
 }
 Vector gradient(const Vector&u)const{
  auto p=physical(u);double q=p[0],m=p[1],mort=p[2],k=std::log(3.0);Vector s,ds;
  for(double a:{2.,4.}){double v=cstar::selectivity::selectivity_logistic(a,m,k);s.push_back(v);ds.push_back(-k*v*(1-v));}
  double total=s[0]+s[1],dt=ds[0]+ds[1],chain=(m-.5)*(5.5-m)/5,prob=.1+.8*s[0]/total,dp=.8*(ds[0]*total-s[0]*dt)/(total*total)*chain;Vector g(3,0);
  for(const auto&r:data){double t=r[1],pred=q*100*std::exp(-mort*t)*total,factor=(pred-r[2])/(r[3]*r[3]);g[0]+=factor*pred;g[1]+=factor*pred*dt/total*chain+(-r[4]/prob+r[5]/(1-prob))*dp;g[2]+=factor*(-mort*t*pred);}
  return g;
 }
};
double callback(const Vector&x,Vector&g,void*context){auto&model=*static_cast<Model*>(context);if(!g.empty())g=model.gradient(x);return model.objective(x).total;}
void uncertainty_summary(const Model&model,const fd::FitResult&report,const std::string&root){
 namespace uc=cstar::uncertainty;using Matrix=uc::Matrix;
 auto numerical=uc::finite_difference_hessian([&](const Vector&u){return model.gradient(u);},report.optimizer_parameters);
 auto curvature=uc::covariance_from_hessian(numerical.raw_hessian);if(!numerical.symmetry_passed||!curvature.success)throw std::runtime_error("Unusable curvature");
 const auto&p=report.parameters;Matrix J={{p[0],0,0},{0,(p[1]-.5)*(5.5-p[1])/5,0},{0,0,p[2]}};
 auto physical=uc::delta_method_covariance(*curvature.covariance,J);auto intervals=uc::wald_intervals(report.optimizer_parameters,*curvature.standard_errors);
 auto lo=model.physical(intervals.lower),hi=model.physical(intervals.upper);for(std::size_t i=0;i<3;++i)if(!(lo[i]<p[i]&&p[i]<hi[i]))throw std::runtime_error("Invalid interval");
 auto flat=[](const Matrix&m){Vector r;for(const auto&row:m)r.insert(r.end(),row.begin(),row.end());return r;};
 std::map<std::string,Vector> outputs={{"hessian",flat(numerical.hessian)},{"covariance",flat(*curvature.covariance)},{"standard_errors",*curvature.standard_errors},{"physical_covariance",flat(physical.covariance)},{"physical_standard_errors",physical.standard_errors}};
 std::ifstream in(root+"/uncertainty_optimizer_expected.csv");if(!in)throw std::runtime_error("Missing uncertainty fixture");std::string line;std::getline(in,line);
 while(std::getline(in,line)){auto split=line.find(',');std::string key=line.substr(0,split),values=line.substr(split+1);std::replace(values.begin(),values.end(),';','|');std::istringstream stream(values);std::string token;Vector expected;while(std::getline(stream,token,'|'))expected.push_back(std::stod(token));const auto&actual=outputs.at(key);if(actual.size()!=expected.size())throw std::runtime_error("Shape mismatch");for(std::size_t i=0;i<actual.size();++i)if(std::abs(actual[i]-expected[i])>1e-7+1e-4*std::abs(expected[i]))throw std::runtime_error("Uncertainty reference failed");}
 std::cout<<"physical SE=";for(double v:physical.standard_errors)std::cout<<v<<' ';std::cout<<"; transformed 95% intervals=";for(std::size_t i=0;i<3;++i)std::cout<<'['<<lo[i]<<','<<hi[i]<<"] ";std::cout<<'\n';
}
fd::FitResult fit(Model&model,Vector start,int maxeval){
 nlopt::opt opt(nlopt::LD_LBFGS,3);opt.set_lower_bounds({-7,-3,-4});opt.set_upper_bounds({-1,3,0});opt.set_min_objective(callback,&model);opt.set_ftol_rel(1e-13);opt.set_xtol_rel(1e-11);opt.set_maxeval(maxeval);
 double value=0;nlopt::result code=opt.optimize(start,value);
 std::string status=code==nlopt::MAXEVAL_REACHED ? "evaluation_limit" : code==nlopt::MAXTIME_REACHED ? "failed" : code>0 ? "converged" : "failed";
 return fd::make_fit_result({"catchability","midpoint","mortality"},model.physical(start),start,model.objective(start),value,model.gradient(start),"NLopt/LD_LBFGS",status,"nlopt_result="+std::to_string(int(code)),-1,opt.get_numevals(),1e-4);
}
struct ProfileObjective {
 const Model* model;double fixed_coordinate;
 Vector embed(const Vector&free)const{return {free[0],fixed_coordinate,free[1]};}
 Vector gradient(const Vector&free)const{auto g=model->gradient(embed(free));return {g[0],g[2]};}
};
double profile_callback(const Vector&free,Vector&g,void*context){const auto&data=*static_cast<ProfileObjective*>(context);if(!g.empty())g=data.gradient(free);return data.model->objective(data.embed(free)).total;}
fd::FitResult profile_refit(const Model&model,const fd::FitResult&reference,double fixed_parameter,int maxeval=500){
 ProfileObjective data{&model,est::inverse_bounded_transform(fixed_parameter,.5,5.5)};Vector free={reference.optimizer_parameters[0],reference.optimizer_parameters[2]};
 nlopt::opt opt(nlopt::LD_LBFGS,2);opt.set_lower_bounds({-7,-4});opt.set_upper_bounds({-1,0});opt.set_min_objective(profile_callback,&data);opt.set_ftol_rel(1e-13);opt.set_xtol_rel(1e-11);opt.set_maxeval(maxeval);
 double value=0;auto code=opt.optimize(free,value);auto full=data.embed(free),converted=model.physical(full);if(std::abs(converted[1]-fixed_parameter)>1e-12)throw std::runtime_error("Fixed profile parameter moved");
 std::string status=code==nlopt::MAXEVAL_REACHED ? "evaluation_limit" : code==nlopt::MAXTIME_REACHED ? "failed" : code>0 ? "converged" : "failed";
 return fd::make_fit_result({"catchability","mortality"},{converted[0],converted[2]},free,model.objective(full),value,data.gradient(free),"NLopt/LD_LBFGS (nuisance)",status,"nlopt_result="+std::to_string(int(code)),-1,opt.get_numevals(),1e-4);
}
void profile_summary(const Model&model,const fd::FitResult&reference,const std::string&root){
 namespace pr=cstar::profiling;auto nominal=read(root+"/profiling_optimizer_grid.csv");std::map<std::string,double> expected;
 std::ifstream in(root+"/profiling_optimizer_expected.csv");if(!in)throw std::runtime_error("Missing profile reference");std::string line;std::getline(in,line);while(std::getline(in,line)){auto comma=line.find(',');expected[line.substr(0,comma)]=std::stod(line.substr(comma+1));}
 double ref=reference.parameters[1];Vector grid;for(const auto&row:nominal)grid.push_back(row[0]);grid.push_back(ref);std::sort(grid.begin(),grid.end());grid.erase(std::unique(grid.begin(),grid.end()),grid.end());Vector costs;std::vector<bool> accepted;
 for(double value:grid){if(value==ref){costs.push_back(reference.objective.total);accepted.push_back(reference.converged);}else{auto report=profile_refit(model,reference,value);costs.push_back(report.objective.total);accepted.push_back(report.converged);}}
 auto profile=pr::likelihood_profile(grid,costs,accepted,ref,reference.objective.total,1e-7);if(!profile.usable)throw std::runtime_error("Unusable nuisance refit");
 auto interval=pr::profile_likelihood_interval(profile,expected.at("cutoff"));if(!interval.complete||interval.sampled_components!=1)throw std::runtime_error("Incomplete profile interval");
 if(std::abs(*interval.lower-expected.at("lower_grid"))>=1e-5||std::abs(*interval.upper-expected.at("upper_grid"))>=1e-5||std::abs(*interval.lower-expected.at("lower_exact"))>=5e-4||std::abs(*interval.upper-expected.at("upper_exact"))>=5e-4)throw std::runtime_error("Profile endpoint reference failed");
 for(const auto&row:nominal){auto i=std::find(grid.begin(),grid.end(),row[0])-grid.begin();if(profile.valid[static_cast<std::size_t>(i)]&&std::abs(profile.delta_nll[static_cast<std::size_t>(i)]-row[1])>=1e-5)throw std::runtime_error("Profile value reference failed");}
 std::vector<std::pair<double,fd::FitResult>> adaptive_reports;
 auto refined=pr::refine_profile_interval(profile,[&](double value){auto report=profile_refit(model,reference,value);adaptive_reports.emplace_back(value,report);return pr::ProfileRefit{report.objective.total,report.converged};},expected.at("cutoff"),1e-6,100);
 if(!refined.complete||refined.evaluations!=static_cast<int>(adaptive_reports.size())||refined.evaluations>100)throw std::runtime_error("Incomplete adaptive profile");
 if(std::abs(*refined.lower-expected.at("lower_exact"))>=1e-6||std::abs(*refined.upper-expected.at("upper_exact"))>=1e-6||(*refined.lower_bracket)[1]-(*refined.lower_bracket)[0]>1e-6||(*refined.upper_bracket)[1]-(*refined.upper_bracket)[0]>1e-6)throw std::runtime_error("Adaptive endpoint reference failed");
 std::cout<<"refined midpoint interval=["<<*refined.lower<<','<<*refined.upper<<"], new nuisance refits="<<refined.evaluations<<'\n';
 std::size_t gap=0;for(std::size_t i=1;i<grid.size();++i)if(std::abs(grid[i]-2.9)<std::abs(grid[gap]-2.9))gap=i;
 auto limited=profile_refit(model,reference,grid[gap],1);if(limited.converged)throw std::runtime_error("Limited nuisance fit accepted");costs[gap]=limited.objective.total;accepted[gap]=limited.converged;
 auto blocked=pr::profile_likelihood_interval(pr::likelihood_profile(grid,costs,accepted,ref,reference.objective.total,1e-7),expected.at("cutoff"));if(blocked.complete||blocked.lower||blocked.lower_status!="failed_refit")throw std::runtime_error("Profile crossed a failed refit");
 std::cout<<"midpoint profile interval=["<<*interval.lower<<','<<*interval.upper<<"], exact=["<<expected.at("lower_exact")<<','<<expected.at("upper_exact")<<"], rejected points="<<profile.failed_points<<", failed-refit check="<<blocked.lower_status<<'\n';
}
void verify_box_optimum(){
 nlopt::opt opt(nlopt::LD_LBFGS,2);opt.set_lower_bounds({0,-2});opt.set_upper_bounds({2,1});
 opt.set_min_objective([](const Vector&x,Vector&g,void*){if(!g.empty()){g[0]=2*(x[0]+1);g[1]=2*(x[1]-3);}return std::pow(x[0]+1,2)+std::pow(x[1]-3,2)+4;},nullptr);
 opt.set_xtol_rel(1e-10);opt.set_maxeval(100);Vector point={1,0};double value=0;auto code=opt.optimize(point,value);
 if(code<=0||code==nlopt::MAXEVAL_REACHED)throw std::runtime_error("Box benchmark optimizer failed");
 Vector gradient={2*(point[0]+1),2*(point[1]-3),-4};point.push_back(2);
 auto diagnostic=fd::box_gradient_diagnostics(point,gradient,{0,-2,2},{2,1,2});
 if(!diagnostic.stationary||diagnostic.gradient_inf_norm!=4||diagnostic.kkt_inf_norm!=0||std::abs(point[0])>1e-10||std::abs(point[1]-1)>1e-10)throw std::runtime_error("Box benchmark diagnostic failed");
 std::cout<<"box optimum: raw gradient norm="<<diagnostic.gradient_inf_norm<<", KKT residual="<<diagnostic.kkt_inf_norm<<'\n';
}
int main(int argc,char**argv){
 verify_box_optimum();
 std::string root=argc>1 ? argv[1] : "tests/fixtures";Model model{read(root+"/optimizer_recovery.csv")};auto starts=read(root+"/optimizer_starts.csv");std::vector<fd::FitResult> reports;std::cout<<std::setprecision(17);
 auto scalar=[&](const Vector&u){return model.objective(u).total;};
 for(const auto&r:starts){Vector start={est::inverse_positive_transform(r[1]),est::inverse_bounded_transform(r[2],.5,5.5),est::inverse_positive_transform(r[3])};if(!fd::check_gradient(model.gradient(start),fd::finite_difference_gradient(scalar,start).gradient).passed)return 1;
  auto report=fit(model,start,500);if(!report.converged)return 1;Vector truth={.02,3,.2},tol={1e-6,1e-4,1e-4};for(std::size_t i=0;i<3;++i)if(std::abs(report.parameters[i]-truth[i])>=tol[i])return 1;
  if(!fd::check_gradient(model.gradient(report.optimizer_parameters),fd::finite_difference_gradient(scalar,report.optimizer_parameters).gradient).passed)return 1;
  double inf=std::numeric_limits<double>::infinity();if(fd::parameter_bound_diagnostics(report.parameters,{0,.5,0},{inf,5.5,inf}).any_near_boundary)return 1;
  uncertainty_summary(model,report,root);
  reports.push_back(report);std::cout<<"start="<<r[0]<<", q="<<report.parameters[0]<<", midpoint="<<report.parameters[1]<<", M="<<report.parameters[2]<<", total="<<report.objective.total<<", gradient="<<*report.gradient_inf_norm<<", converged="<<report.converged<<'\n';
 }
 profile_summary(model,*std::min_element(reports.begin(),reports.end(),[](const auto&a,const auto&b){return a.objective.total<b.objective.total;}),root);
 auto failed=fit(model,{std::log(.01),est::inverse_bounded_transform(2,.5,5.5),std::log(.1)},1);if(failed.converged||failed.backend_status!="evaluation_limit")return 1;
 for(const auto&r:reports)if(std::abs(r.objective.total-reports[0].objective.total)>1e-7)return 1;
 std::cout<<"limited run="<<failed.backend_status<<", converged="<<failed.converged<<'\n';
 for(std::size_t i=0;i<reports[0].objective.names.size();++i)std::cout<<reports[0].objective.names[i]<<'='<<reports[0].objective.contributions[i]<<'\n';
}
