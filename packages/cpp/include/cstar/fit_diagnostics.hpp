#ifndef CSTAR_FIT_DIAGNOSTICS_HPP
#define CSTAR_FIT_DIAGNOSTICS_HPP
#include <cstar/estimation.hpp>
#include <functional>
#include <optional>
namespace cstar::fit_diagnostics {
using Vector=observations::Vector;
namespace detail {
inline void vector(const Vector& x){observations::detail::check(!x.empty());for(double v:x)observations::detail::finite({v});}
inline void names(const std::vector<std::string>& values){std::set<std::string> unique;observations::detail::check(!values.empty());for(const auto& n:values)observations::detail::check(!n.empty()&&unique.insert(n).second);}
inline int count(double x){observations::detail::finite({x});observations::detail::check(x>=-1&&x<=2147483647&&x==std::floor(x));return static_cast<int>(x);}
}
struct FiniteDifferenceGradient {Vector parameters;double objective;Vector gradient,forward_steps,backward_steps;int evaluations;double relative_step;};
inline FiniteDifferenceGradient finite_difference_gradient(const std::function<double(const Vector&)>& objective,const Vector& parameters,double relative_step=1e-5){
 detail::vector(parameters);observations::detail::finite({relative_step});observations::detail::check(bool(objective)&&relative_step>0&&relative_step<=.1&&parameters.size()<=(2147483647-1)/2);
 FiniteDifferenceGradient r;r.parameters=parameters;r.objective=objective(Vector(parameters));observations::detail::finite({r.objective});r.relative_step=relative_step;r.evaluations=static_cast<int>(2*parameters.size()+1);
 for(std::size_t i=0;i<parameters.size();++i){
  double x=parameters[i],h=relative_step*std::max(1.0,std::abs(x)),xp=x+h,xm=x-h;observations::detail::check(std::isfinite(xp)&&std::isfinite(xm)&&xm<x&&x<xp);
  double hf=xp-x,hb=x-xm;Vector plus=parameters,minus=parameters;plus[i]=xp;minus[i]=xm;
  double fp=objective(plus),fm=objective(minus);observations::detail::finite({fp,fm});
  double sf=observations::normal_residual(fp,r.objective,hf),sb=observations::normal_residual(r.objective,fm,hb);observations::detail::finite({sf,sb});
  double d=(hb/(hf+hb))*sf+(hf/(hf+hb))*sb;observations::detail::finite({d});r.gradient.push_back(d);r.forward_steps.push_back(hf);r.backward_steps.push_back(hb);
 }
 return r;
}
struct GradientCheck {Vector analytic,numerical,absolute_errors,tolerances,scaled_errors;double absolute_tolerance,relative_tolerance;bool passed;};
inline GradientCheck check_gradient(const Vector& analytic,const Vector& numerical,double absolute_tolerance=1e-5,double relative_tolerance=1e-4){
 detail::vector(analytic);detail::vector(numerical);observations::detail::finite({absolute_tolerance,relative_tolerance});
 observations::detail::check(analytic.size()==numerical.size()&&absolute_tolerance>=0&&relative_tolerance>=0&&relative_tolerance<1&&(absolute_tolerance>0||relative_tolerance>0));
 GradientCheck r;r.analytic=analytic;r.numerical=numerical;r.absolute_tolerance=absolute_tolerance;r.relative_tolerance=relative_tolerance;r.passed=true;
 for(std::size_t i=0;i<analytic.size();++i){double e=std::abs(analytic[i]-numerical[i]),t=absolute_tolerance+relative_tolerance*std::max(std::abs(analytic[i]),std::abs(numerical[i]));observations::detail::finite({t});r.absolute_errors.push_back(e);r.tolerances.push_back(t);r.scaled_errors.push_back(t>0 ? std::abs(observations::normal_residual(analytic[i],numerical[i],t)) : e==0 ? 0 : std::numeric_limits<double>::infinity());r.passed=r.passed&&e<=t;}
 return r;
}
struct BoundDiagnostics {Vector parameters,lower,upper,lower_distances,upper_distances;std::vector<bool> near_lower,near_upper,fixed;double tolerance;bool any_near_boundary;};
inline BoundDiagnostics parameter_bound_diagnostics(const Vector& parameters,const Vector& lower,const Vector& upper,double tolerance=1e-6){
 detail::vector(parameters);observations::detail::finite({tolerance});observations::detail::check(parameters.size()==lower.size()&&parameters.size()==upper.size()&&tolerance>=0&&tolerance<1);
 BoundDiagnostics r;r.parameters=parameters;r.lower=lower;r.upper=upper;r.tolerance=tolerance;r.any_near_boundary=false;
 for(std::size_t i=0;i<parameters.size();++i){double x=parameters[i],l=lower[i],u=upper[i];observations::detail::check(!std::isnan(l)&&!std::isnan(u)&&l!=std::numeric_limits<double>::infinity()&&u!=-std::numeric_limits<double>::infinity()&&l<=x&&x<=u);
  double dl=x-l,du=u-x;bool nl=std::isfinite(l)&&dl<=tolerance*std::max({1.0,std::abs(x),std::abs(l)}),nu=std::isfinite(u)&&du<=tolerance*std::max({1.0,std::abs(x),std::abs(u)});
  r.lower_distances.push_back(dl);r.upper_distances.push_back(du);r.near_lower.push_back(nl);r.near_upper.push_back(nu);r.fixed.push_back(l==u);r.any_near_boundary=r.any_near_boundary||nl||nu;
 }
 return r;
}
struct FitResult {
 std::vector<std::string> parameter_names;Vector parameters,optimizer_parameters;estimation::Objective objective;double reported_objective;std::optional<Vector> gradient;std::optional<double> gradient_inf_norm;
 std::string optimizer,backend_status,message;int iterations,evaluations;double gradient_tolerance,objective_tolerance;bool objective_consistent,gradient_available,gradient_small,diagnostics_passed,converged;
};
inline FitResult make_fit_result(const std::vector<std::string>& parameter_names,const Vector& parameters,const Vector& optimizer_parameters,const estimation::Objective& objective,double reported_objective,const std::optional<Vector>& gradient,
                                 const std::string& optimizer,const std::string& backend_status,const std::string& message,double iterations,double evaluations,double gradient_tolerance=1e-5,double objective_tolerance=1e-8){
 detail::names(parameter_names);detail::vector(parameters);detail::vector(optimizer_parameters);observations::detail::check(parameter_names.size()==parameters.size()&&parameters.size()==optimizer_parameters.size()&&!optimizer.empty());
 observations::detail::check(backend_status=="converged"||backend_status=="iteration_limit"||backend_status=="evaluation_limit"||backend_status=="failed"||backend_status=="unknown");
 observations::detail::check(!std::isnan(reported_objective)&&reported_objective!=-std::numeric_limits<double>::infinity());
 if(gradient){detail::vector(*gradient);observations::detail::check(gradient->size()==parameters.size());}
 observations::detail::finite({gradient_tolerance,objective_tolerance});observations::detail::check(gradient_tolerance>=0&&objective_tolerance>=0&&objective_tolerance<1);
 FitResult r;r.parameter_names=parameter_names;r.parameters=parameters;r.optimizer_parameters=optimizer_parameters;r.objective=estimation::assemble_objective(objective.names,objective.contributions,objective.weights);r.reported_objective=reported_objective;r.gradient=gradient;
 r.optimizer=optimizer;r.backend_status=backend_status;r.message=message;r.iterations=detail::count(iterations);r.evaluations=detail::count(evaluations);r.gradient_tolerance=gradient_tolerance;r.objective_tolerance=objective_tolerance;r.gradient_available=bool(gradient);
 if(gradient){double norm=0;for(double g:*gradient)norm=std::max(norm,std::abs(g));r.gradient_inf_norm=norm;}
 double total=r.objective.total;r.objective_consistent=std::isfinite(total)&&std::isfinite(reported_objective)&&std::abs(total-reported_objective)<=objective_tolerance*std::max({1.0,std::abs(total),std::abs(reported_objective)});
 r.gradient_small=gradient&&*r.gradient_inf_norm<=gradient_tolerance;r.diagnostics_passed=r.objective_consistent&&r.gradient_small;r.converged=backend_status=="converged"&&r.diagnostics_passed;return r;
}
struct BoxGradientDiagnostics {
 Vector parameters,gradient,lower,upper;std::vector<bool> active_lower,active_upper,fixed;
 Vector kkt_gradient;double gradient_inf_norm,kkt_inf_norm,gradient_tolerance;bool stationary;
};
inline BoxGradientDiagnostics box_gradient_diagnostics(const Vector& parameters,const Vector& gradient,const Vector& lower,const Vector& upper,double gradient_tolerance=1e-5){
 auto b=parameter_bound_diagnostics(parameters,lower,upper,0);detail::vector(gradient);
 observations::detail::finite({gradient_tolerance});observations::detail::check(gradient.size()==parameters.size()&&gradient_tolerance>=0);
 BoxGradientDiagnostics r;r.parameters=b.parameters;r.gradient=gradient;r.lower=b.lower;r.upper=b.upper;r.fixed=b.fixed;
 r.gradient_tolerance=gradient_tolerance;r.gradient_inf_norm=0;r.kkt_inf_norm=0;
 for(std::size_t i=0;i<parameters.size();++i){
  bool l=parameters[i]==lower[i],u=parameters[i]==upper[i];double g=gradient[i];
  double v=b.fixed[i] ? 0 : l ? std::min(g,0.0) : u ? std::max(g,0.0) : g;
  r.active_lower.push_back(l);r.active_upper.push_back(u);r.kkt_gradient.push_back(v);
  r.gradient_inf_norm=std::max(r.gradient_inf_norm,std::abs(g));r.kkt_inf_norm=std::max(r.kkt_inf_norm,std::abs(v));
 }
 r.stationary=r.kkt_inf_norm<=gradient_tolerance;return r;
}

}
#endif
