#ifndef CSTAR_BOOTSTRAP_HPP
#define CSTAR_BOOTSTRAP_HPP
#include <cstar/fit_diagnostics.hpp>
namespace cstar::bootstrap {
using Vector=observations::Vector;
struct BootstrapInterval {
 double estimate;Vector replicate_estimates;std::vector<bool> accepted;Vector successful_estimates;
 int attempted,successful,failed;double confidence;std::string method;
 std::optional<double> bootstrap_mean,bias,standard_error,bias_mc_standard_error,lower,upper;std::string status;bool usable;
};
inline BootstrapInterval bootstrap_interval(double estimate,const Vector&replicate_estimates,const std::vector<bool>&accepted,double confidence=.95,const std::string&method="percentile"){
 observations::detail::finite({estimate,confidence});observations::detail::check(confidence>0&&confidence<1&&(method=="percentile"||method=="basic"));
 observations::detail::check(!replicate_estimates.empty()&&replicate_estimates.size()==accepted.size()&&replicate_estimates.size()<=2147483647);
 BootstrapInterval r;r.estimate=estimate;r.replicate_estimates=replicate_estimates;r.accepted=accepted;r.confidence=confidence;r.method=method;
 for(std::size_t i=0;i<replicate_estimates.size();++i){double v=replicate_estimates[i];observations::detail::check(std::isfinite(v)||(std::isnan(v)&&!accepted[i]));if(accepted[i])r.successful_estimates.push_back(v);}
 r.attempted=static_cast<int>(replicate_estimates.size());r.successful=static_cast<int>(r.successful_estimates.size());r.failed=r.attempted-r.successful;r.status="insufficient_success";r.usable=false;
 if(r.successful==0)return r;
 double peak=0;for(double v:r.successful_estimates)peak=std::max(peak,std::abs(v));Vector scaled;for(double v:r.successful_estimates)scaled.push_back(peak>0 ? v/peak : 0);
 double total=observations::detail::sum(r.successful_estimates),mean;
 if(std::isfinite(total))mean=total/r.successful;else{Vector divided;for(double v:r.successful_estimates)divided.push_back(v/r.successful);mean=observations::detail::sum(divided);}
 if(!std::isfinite(mean))mean=(observations::detail::sum(scaled)/r.successful)*peak;
 double center=peak>0 ? mean/peak : 0;r.bootstrap_mean=mean;r.bias=*r.bootstrap_mean-estimate;observations::detail::finite({*r.bootstrap_mean,*r.bias});
 if(r.successful<2)return r;
 Vector squares;for(double v:scaled)squares.push_back(std::pow(v-center,2));double sd=peak*std::sqrt(observations::detail::sum(squares)/(r.successful-1));observations::detail::finite({sd});
 Vector ordered=r.successful_estimates;std::sort(ordered.begin(),ordered.end());double h=(r.successful-1)*((1-confidence)/2),fraction=h-std::floor(h);auto index=static_cast<std::size_t>(std::floor(h));
 auto quantile=[&](const Vector&sequence){double v=sequence[index]*(1-fraction)+sequence[index+1]*fraction;observations::detail::finite({v});return v;};
 double lower=quantile(ordered);std::reverse(ordered.begin(),ordered.end());double upper=quantile(ordered);
 if(method=="basic"){double lo=estimate+(estimate-upper),hi=estimate+(estimate-lower);observations::detail::finite({lo,hi});lower=lo;upper=hi;}
 r.standard_error=sd;r.bias_mc_standard_error=sd/std::sqrt(double(r.successful));r.lower=lower;r.upper=upper;r.status=r.failed==0 ? "ok" : "partial";r.usable=true;return r;
}
}
#endif
