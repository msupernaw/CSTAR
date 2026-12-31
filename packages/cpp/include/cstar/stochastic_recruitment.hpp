#ifndef CSTAR_STOCHASTIC_RECRUITMENT_HPP
#define CSTAR_STOCHASTIC_RECRUITMENT_HPP
#include <cstar/estimation.hpp>
namespace cstar::stochastic_recruitment {
using Vector=observations::Vector;
struct DeviationPath {
 double sigma,rho;std::string initialization;double initial;
 Vector deviations,conditional_means,innovation_sds,marginal_means,marginal_variances,standardized_innovations;
};
namespace detail {
inline void vector(const Vector& values){observations::detail::check(!values.empty());for(double x:values)observations::detail::finite({x});}
inline DeviationPath build(const Vector& values,double sigma,double rho,const std::string& initialization,double initial,bool generated){
 vector(values);observations::detail::finite({sigma,rho,initial});observations::detail::check(sigma>=0&&std::abs(rho)<1);
 observations::detail::check(initialization=="stationary"||initialization=="conditional");observations::detail::check(initialization!="stationary"||initial==0);
 double first_sd=initialization=="stationary" ? sigma/std::sqrt((1-rho)*(1+rho)) : sigma;
 observations::detail::check(std::isfinite(first_sd)&&std::isfinite(first_sd*first_sd)&&std::isfinite(sigma*sigma));
 DeviationPath r;r.sigma=sigma;r.rho=rho;r.initialization=initialization;r.initial=initial;double previous=initial,mu=initial,variance=0;
 for(std::size_t i=0;i<values.size();++i){
  double cm=i==0&&initialization=="stationary" ? 0 : rho*previous,sd=i==0 ? first_sd : sigma;
  mu=initialization=="stationary" ? 0 : rho*mu;variance=initialization=="stationary" ? first_sd*first_sd : (rho*rho)*variance+sigma*sigma;
  observations::detail::check(std::isfinite(variance));double value=generated ? cm+sd*values[i] : values[i];observations::detail::finite({value});
  double z=generated ? values[i] : observations::normal_residual(value,cm,sd);
  r.deviations.push_back(value);r.conditional_means.push_back(cm);r.innovation_sds.push_back(sd);r.marginal_means.push_back(mu);r.marginal_variances.push_back(variance);r.standardized_innovations.push_back(z);previous=value;
 }
 return r;
}
}
/// Gaussian log-deviation path from supplied standard normal innovations; sigma is innovation SD.
inline DeviationPath recruitment_deviation_path(const Vector& innovations,double sigma,double rho=0,const std::string& initialization="stationary",double initial=0){return detail::build(innovations,sigma,rho,initialization,initial,true);}
struct DeviationDiagnostics {DeviationPath path;Vector nll_by_year;double total_nll;};
inline DeviationDiagnostics recruitment_deviation_diagnostics(const Vector& deviations,double sigma,double rho=0,const std::string& initialization="stationary",double initial=0){
 observations::detail::finite({sigma});observations::detail::check(sigma>0);DeviationDiagnostics r;r.path=detail::build(deviations,sigma,rho,initialization,initial,false);std::vector<std::string> names;
 for(std::size_t i=0;i<deviations.size();++i){r.nll_by_year.push_back(observations::normal_nll(deviations[i],r.path.conditional_means[i],r.path.innovation_sds[i]));names.push_back("deviation_"+std::to_string(i+1));}
 r.total_nll=estimation::assemble_objective(names,r.nll_by_year).total;return r;
}
/// Full joint density NLL of log deviations, not recruitment amounts.
inline double recruitment_deviation_nll(const Vector& deviations,double sigma,double rho=0,const std::string& initialization="stationary",double initial=0){return recruitment_deviation_diagnostics(deviations,sigma,rho,initialization,initial).total_nll;}
inline Vector apply_recruitment_deviations(const Vector& baseline,const Vector& deviations,const Vector& marginal_means,const Vector& marginal_variances,const std::string& parameterization="mean"){
 population::detail::vector(baseline);detail::vector(deviations);detail::vector(marginal_means);population::detail::vector(marginal_variances);
 observations::detail::check(baseline.size()==deviations.size()&&baseline.size()==marginal_means.size()&&baseline.size()==marginal_variances.size());observations::detail::check(parameterization=="mean"||parameterization=="median");Vector result;
 for(std::size_t i=0;i<baseline.size();++i){
  double b=baseline[i],e=deviations[i],m=marginal_means[i],v=marginal_variances[i];
  if(b==0||(e==m&&(parameterization=="median"||v==0))){result.push_back(b);continue;}
  Vector terms={std::log(b),e,-m,parameterization=="mean" ? -v/2 : 0};double scale=0;for(double x:terms)scale=std::max(scale,std::abs(x));
  Vector scaled;for(double x:terms)scaled.push_back(scale==0 ? 0 : x/scale);double logvalue=scale*observations::detail::sum(scaled);observations::detail::check(!std::isnan(logvalue));result.push_back(population::detail::exponential(logvalue));
 }
 return result;
}
struct StochasticRecruitment {Vector baseline;std::string parameterization;DeviationPath path;Vector recruitment;};
inline StochasticRecruitment stochastic_recruitment(const Vector& baseline,const Vector& innovations,double sigma,double rho=0,const std::string& initialization="stationary",double initial=0,const std::string& parameterization="mean"){
 population::detail::vector(baseline);StochasticRecruitment r;r.baseline=baseline;r.parameterization=parameterization;r.path=recruitment_deviation_path(innovations,sigma,rho,initialization,initial);
 r.recruitment=apply_recruitment_deviations(baseline,r.path.deviations,r.path.marginal_means,r.path.marginal_variances,parameterization);return r;
}
}
#endif
