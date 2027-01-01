// Optional NLopt adapter. See examples/optimizers/README.md.
#include <cstar/uncertainty.hpp>
#include <cstar/profiling.hpp>
#include <cstar/bootstrap.hpp>
#include <filesystem>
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
struct BootstrapFit {fd::FitResult report;fd::BoxGradientDiagnostics box;bool accepted;};
BootstrapFit bootstrap_refit(Model&model,Vector start,int maxeval=500){
 nlopt::opt opt(nlopt::LD_LBFGS,3);opt.set_lower_bounds({-7,-3,-4});opt.set_upper_bounds({-1,3,0});opt.set_min_objective(callback,&model);opt.set_ftol_rel(1e-13);opt.set_xtol_rel(1e-11);opt.set_maxeval(maxeval);
 double value=std::numeric_limits<double>::infinity();std::string status,message;
 try{auto code=opt.optimize(start,value);status=code==nlopt::MAXEVAL_REACHED ? "evaluation_limit" : code==nlopt::MAXTIME_REACHED ? "failed" : code>0 ? "converged" : "failed";message="nlopt_result="+std::to_string(int(code));}
 catch(const std::runtime_error&e){status="failed";message=std::string("NLopt exception: ")+e.what();value=std::numeric_limits<double>::infinity();}
 auto report=fd::make_fit_result({"catchability","midpoint","mortality"},model.physical(start),start,model.objective(start),value,model.gradient(start),"NLopt/LD_LBFGS (bootstrap)",status,message,-1,opt.get_numevals(),1e-4);
 auto box=fd::box_gradient_diagnostics(report.optimizer_parameters,*report.gradient,{-7,-3,-4},{-1,3,0},1e-4);
 bool accepted=report.backend_status=="converged"&&report.objective_consistent&&box.stationary;return {report,box,accepted};
}
std::string csv_cell(const std::string&s){std::string result="\"";for(char c:s){if(c=='\"')result+='\"';result+=c;}return result+'\"';}
std::string number(double x){std::ostringstream out;out<<std::setprecision(17)<<x;return out.str();}
std::string truth(bool x){return x ? "true" : "false";}
void bootstrap_summary(const Model&original,const fd::FitResult&reference,const std::string&root){
 namespace bs=cstar::bootstrap;auto settings=read(root+"/optimizer_bootstrap_settings.csv").at(0);auto oracle=read(root+"/optimizer_bootstrap_fit_expected.csv"),full=read(root+"/optimizer_bootstrap_summary_expected.csv");
 if(!reference.converged||settings[0]!=199)throw std::runtime_error("Invalid bootstrap reference");
 Vector tolerances={2e-7,2e-5,2e-5};std::vector<std::string> names={"catchability","midpoint","mortality"};std::vector<Model> datasets(199,original);
 auto pars=reference.parameters;Vector selection;for(double a:{2.,4.})selection.push_back(cstar::selectivity::selectivity_logistic(a,pars[1],std::log(3.)));double prob=.1+.8*selection[0]/(selection[0]+selection[1]);
 for(const auto&d:read(root+"/optimizer_bootstrap_data.csv")){
  auto index=static_cast<std::size_t>(d[0]-1),survey=static_cast<std::size_t>(d[1]-1);const auto&design=original.data.at(survey);int n=static_cast<int>(design[4]+design[5]);double u=d[3];
  if(d[4]!=design[1]||d[5]!=design[3]||d[6]!=n||!(u>0&&u<1))throw std::runtime_error("Bootstrap design mismatch");
  double mass=std::pow(1-prob,n),cdf=mass;int k=0;while(u>cdf&&k<n){++k;mass*=double(n-k+1)/k*prob/(1-prob);cdf+=mass;}
  double predicted=obs::survey_index({100,100},{pars[2],pars[2]},selection,{1,1},design[1],pars[0]).expected_index,observed=predicted+design[3]*d[2];
  if(std::abs(observed-d[7])>=1e-6||k!=d[8]||n-k!=d[9])throw std::runtime_error("Independent bootstrap data mismatch");
  auto&row=datasets.at(index).data.at(survey);row[2]=observed;row[4]=k;row[5]=n-k;
 }
 std::vector<BootstrapFit> reports;std::vector<bool> flags;
 for(std::size_t i=0;i<datasets.size();++i){auto&model=datasets[i];
  if(i==0||i==99||i==198||oracle.at(i)[5]==1)if(!fd::check_gradient(model.gradient(reference.optimizer_parameters),fd::finite_difference_gradient([&](const Vector&u){return model.objective(u).total;},reference.optimizer_parameters).gradient).passed)throw std::runtime_error("Bootstrap gradient mismatch");
  auto fitted=bootstrap_refit(model,reference.optimizer_parameters);reports.push_back(fitted);flags.push_back(fitted.accepted);
  if(fitted.accepted){
   Vector expected={oracle.at(i)[1],oracle.at(i)[2],oracle.at(i)[3]};for(std::size_t j=0;j<3;++j)if(std::abs(fitted.report.parameters[j]-expected[j])>tolerances[j])throw std::runtime_error("Independent bootstrap parameter mismatch");
   Vector u={std::log(expected[0]),est::inverse_bounded_transform(expected[1],.5,5.5),std::log(expected[2])};double cost=model.objective(u).total;
   if(std::abs(cost-oracle[i][4])>=1e-5||std::abs(fitted.report.objective.total-cost)>=1e-6)throw std::runtime_error("Independent bootstrap objective mismatch");
  }else std::cout<<"rejected bootstrap "<<i+1<<' '<<fitted.report.backend_status<<' '<<fitted.report.message<<", KKT="<<fitted.box.kkt_inf_norm<<'\n';
 }
 auto successful=std::count(flags.begin(),flags.end(),true);if(successful<2)throw std::runtime_error("Insufficient bootstrap fits");
 auto statistics=[](const bs::BootstrapInterval&r){return Vector{*r.bootstrap_mean,*r.bias,*r.standard_error,*r.bias_mc_standard_error,*r.lower,*r.upper};};std::vector<bs::BootstrapInterval> percentile;
 for(std::size_t j=0;j<3;++j){Vector raw,expected;for(std::size_t i=0;i<reports.size();++i){raw.push_back(reports[i].report.parameters[j]);expected.push_back(oracle[i][j+1]);}
  for(int method:{0,1}){std::string kind=method==0 ? "percentile" : "basic";auto answer=bs::bootstrap_interval(pars[j],raw,flags,settings[5],kind),conditional=bs::bootstrap_interval(pars[j],expected,flags,settings[5],kind);auto a=statistics(answer),c=statistics(conditional);
   for(std::size_t k=0;k<a.size();++k)if(std::abs(a[k]-c[k])>=2*tolerances[j])throw std::runtime_error("Conditional bootstrap summary mismatch");
   if(successful==199){auto row=std::find_if(full.begin(),full.end(),[&](const Vector&r){return r[0]==j+1&&r[1]==method;});if(row==full.end())throw std::runtime_error("Missing bootstrap summary");for(std::size_t k=0;k<a.size();++k)if(std::abs(a[k]-(*row)[k+2])>=2*tolerances[j])throw std::runtime_error("Full bootstrap summary mismatch");}
   if(method==0)percentile.push_back(answer);
   std::cout<<"bootstrap "<<names[j]<<' '<<kind<<", interval=["<<*answer.lower<<','<<*answer.upper<<"], bias="<<*answer.bias<<", SE="<<*answer.standard_error<<", bias MC SE="<<*answer.bias_mc_standard_error<<", successful="<<answer.successful<<", failed="<<answer.failed<<'\n';
  }
 }
 auto limited=bootstrap_refit(datasets[0],reference.optimizer_parameters,1);if(limited.accepted||limited.report.backend_status=="converged")throw std::runtime_error("Limited bootstrap replay accepted");
 auto replay_flags=flags;replay_flags.push_back(false);for(std::size_t j=0;j<3;++j){Vector raw;for(const auto&r:reports)raw.push_back(r.report.parameters[j]);raw.push_back(limited.report.parameters[j]);auto augmented=bs::bootstrap_interval(pars[j],raw,replay_flags);if(augmented.failed!=200-successful||augmented.successful!=successful||augmented.lower!=percentile[j].lower||augmented.upper!=percentile[j].upper)throw std::runtime_error("Limited replay accounting mismatch");}
 Model stress_data=original;for(auto&r:stress_data.data)r[2]=2;auto stress=bootstrap_refit(stress_data,reference.optimizer_parameters);auto stress_expected=read(root+"/optimizer_bootstrap_bound_expected.csv").at(0);
 if(!stress.accepted||!stress.box.active_lower[2]||stress.report.gradient_small)throw std::runtime_error("Boundary stress fit qualification failed");
 for(std::size_t j=0;j<3;++j)if(std::abs(stress.report.parameters[j]-stress_expected[j])>=tolerances[j])throw std::runtime_error("Boundary stress parameter mismatch");
 if(std::abs(stress.report.objective.total-stress_expected[3])>=1e-6)throw std::runtime_error("Boundary stress objective mismatch");
 auto path=std::filesystem::absolute(root).lexically_normal().parent_path().parent_path()/"build/examples/bootstrap-cpp.csv";std::filesystem::create_directories(path.parent_path());std::ofstream out(path);if(!out)throw std::runtime_error("Cannot write bootstrap reports");
 out<<"kind,replicate,accepted,backend_status,message,objective_consistent,gradient_inf_norm,kkt_inf_norm,active_bounds,catchability,midpoint,mortality,objective,iterations,evaluations,log_catchability,midpoint_coordinate,log_mortality,objective_components,raw_gradient_converged,gradient_log_catchability,gradient_midpoint_coordinate,gradient_log_mortality,reported_objective,optimizer\n";
 auto emit=[&](const std::string&kind,int id,const BootstrapFit&v){const auto&r=v.report;const auto&b=v.box;std::string components;for(std::size_t i=0;i<r.objective.names.size();++i){if(i)components+='|';components+=r.objective.names[i]+'='+number(r.objective.weighted_contributions[i]);}
  bool active=std::any_of(b.active_lower.begin(),b.active_lower.end(),[](bool x){return x;})||std::any_of(b.active_upper.begin(),b.active_upper.end(),[](bool x){return x;});
  std::vector<std::string> fields={kind,std::to_string(id),truth(v.accepted),r.backend_status,r.message,truth(r.objective_consistent),number(*r.gradient_inf_norm),number(b.kkt_inf_norm),truth(active),number(r.parameters[0]),number(r.parameters[1]),number(r.parameters[2]),number(r.objective.total),std::to_string(r.iterations),std::to_string(r.evaluations),number(r.optimizer_parameters[0]),number(r.optimizer_parameters[1]),number(r.optimizer_parameters[2]),components,truth(r.converged),number((*r.gradient)[0]),number((*r.gradient)[1]),number((*r.gradient)[2]),number(r.reported_objective),r.optimizer};
  for(std::size_t i=0;i<fields.size();++i){if(i)out<<',';out<<csv_cell(fields[i]);}out<<'\n';
 };
 BootstrapFit source{reference,fd::box_gradient_diagnostics(reference.optimizer_parameters,*reference.gradient,{-7,-3,-4},{-1,3,0},1e-4),true};emit("reference",0,source);
 for(std::size_t i=0;i<reports.size();++i)emit("bootstrap",static_cast<int>(i+1),reports[i]);emit("limited_replay",1,limited);emit("boundary_stress",0,stress);
 std::cout<<"bootstrap accepted "<<successful<<" of 199, limited replay="<<limited.report.backend_status<<", boundary stress accepted="<<stress.accepted<<", reports="<<path<<'\n';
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
 const auto&reference=*std::min_element(reports.begin(),reports.end(),[](const auto&a,const auto&b){return a.objective.total<b.objective.total;});
 profile_summary(model,reference,root);
 bootstrap_summary(model,reference,root);
 auto failed=fit(model,{std::log(.01),est::inverse_bounded_transform(2,.5,5.5),std::log(.1)},1);if(failed.converged||failed.backend_status!="evaluation_limit")return 1;
 for(const auto&r:reports)if(std::abs(r.objective.total-reports[0].objective.total)>1e-7)return 1;
 std::cout<<"limited run="<<failed.backend_status<<", converged="<<failed.converged<<'\n';
 for(std::size_t i=0;i<reports[0].objective.names.size();++i)std::cout<<reports[0].objective.names[i]<<'='<<reports[0].objective.contributions[i]<<'\n';
}
