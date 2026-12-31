#ifndef CSTAR_PROFILING_HPP
#define CSTAR_PROFILING_HPP
#include <cstar/fit_diagnostics.hpp>
#include <cstddef>
namespace cstar::profiling {
using Vector=observations::Vector;
struct LikelihoodProfile {Vector grid,nll;std::vector<bool> accepted,valid;Vector delta_nll;double reference_parameter,reference_nll,nll_tolerance;std::string status;bool usable;int failed_points,accepted_points;};
inline LikelihoodProfile likelihood_profile(const Vector&grid,const Vector&nll,const std::vector<bool>&accepted,double reference_parameter,double reference_nll,double nll_tolerance=1e-8){
 fit_diagnostics::detail::vector(grid);observations::detail::check(grid.size()==nll.size()&&grid.size()==accepted.size()&&grid.size()<=2147483647);
 for(std::size_t i=1;i<grid.size();++i)observations::detail::check(grid[i-1]<grid[i]);
 observations::detail::finite({reference_parameter,reference_nll,nll_tolerance});observations::detail::check(nll_tolerance>=0);auto position=std::find(grid.begin(),grid.end(),reference_parameter);observations::detail::check(position!=grid.end());
 LikelihoodProfile r;r.grid=grid;r.nll=nll;r.accepted=accepted;r.reference_parameter=reference_parameter;r.reference_nll=reference_nll;r.nll_tolerance=nll_tolerance;r.accepted_points=0;bool better=false;
 for(std::size_t i=0;i<grid.size();++i){observations::detail::check(!std::isnan(nll[i])&&nll[i]!=-std::numeric_limits<double>::infinity());bool valid=accepted[i]&&std::isfinite(nll[i]);r.valid.push_back(valid);if(valid){++r.accepted_points;double d=nll[i]-reference_nll;observations::detail::finite({d});better=better||d< -nll_tolerance;r.delta_nll.push_back(std::max(0.0,d));}else r.delta_nll.push_back(std::numeric_limits<double>::infinity());}
 std::size_t anchor=static_cast<std::size_t>(position-grid.begin());bool anchor_ok=r.valid[anchor]&&std::abs(nll[anchor]-reference_nll)<=nll_tolerance;if(anchor_ok)r.delta_nll[anchor]=0;
 r.status=!anchor_ok ? "invalid_anchor" : better ? "better_minimum" : "ok";r.usable=r.status=="ok";r.failed_points=static_cast<int>(grid.size())-r.accepted_points;return r;
}
struct ProfileInterval {LikelihoodProfile profile;double cutoff;std::optional<double> lower,upper;std::string lower_status,upper_status;std::optional<Vector> lower_bracket,upper_bracket;bool complete;std::string status;int sampled_components;};
inline ProfileInterval profile_likelihood_interval(const LikelihoodProfile&profile,double cutoff=1.920729410347062){
 auto p=likelihood_profile(profile.grid,profile.nll,profile.accepted,profile.reference_parameter,profile.reference_nll,profile.nll_tolerance);observations::detail::finite({cutoff});observations::detail::check(cutoff>0);
 ProfileInterval r;r.profile=p;r.cutoff=cutoff;r.lower_status=r.upper_status="invalid_profile";r.complete=false;r.status=p.status;r.sampled_components=0;if(!p.usable)return r;
 bool previous=false;for(std::size_t i=0;i<p.grid.size();++i){bool inside=p.valid[i]&&p.delta_nll[i]<=cutoff;if(inside&&!previous)++r.sampled_components;previous=inside;}
 auto anchor=std::find(p.grid.begin(),p.grid.end(),p.reference_parameter)-p.grid.begin();
 for(int direction:{-1,1}){auto inner=anchor,outer=inner+direction;std::optional<double> endpoint;std::optional<Vector> bracket;std::string status="grid_limit";
  while(outer>=0&&outer<static_cast<std::ptrdiff_t>(p.grid.size())){
   auto i=static_cast<std::size_t>(inner),o=static_cast<std::size_t>(outer);if(!p.valid[o]){status="failed_refit";break;}
   if(p.delta_nll[o]>cutoff){double a=p.grid[i],b=p.grid[o],di=p.delta_nll[i],dout=p.delta_nll[o],fraction=(cutoff-di)/(dout-di);double value=di==cutoff ? a : a*(1-fraction)+b*fraction;observations::detail::finite({value});endpoint=value;status=di==cutoff ? "grid_point" : "interpolated";bracket=Vector{std::min(a,b),std::max(a,b)};break;}
   inner=outer;outer+=direction;
  }
  if(direction<0){r.lower=endpoint;r.lower_status=status;r.lower_bracket=bracket;}else{r.upper=endpoint;r.upper_status=status;r.upper_bracket=bracket;}
 }
 r.complete=r.lower.has_value()&&r.upper.has_value();r.status=r.complete ? "complete" : "incomplete";return r;
}
struct ProfileRefit {double nll;bool accepted;};
struct RefinedProfileInterval {
 LikelihoodProfile profile;double cutoff,parameter_tolerance;int max_evaluations,evaluations,lower_evaluations,upper_evaluations;
 std::optional<double> lower,upper;std::string lower_status,upper_status;std::optional<Vector> lower_bracket,upper_bracket;
 bool complete;std::string status;int sampled_components;
};
inline RefinedProfileInterval refine_profile_interval(const LikelihoodProfile&profile,const std::function<ProfileRefit(double)>&refit,
 double cutoff=1.920729410347062,double parameter_tolerance=1e-6,double max_evaluations=100){
 auto initial=profile_likelihood_interval(profile,cutoff);auto p=initial.profile;
 observations::detail::finite({parameter_tolerance,max_evaluations});
 observations::detail::check(bool(refit)&&parameter_tolerance>0&&max_evaluations==std::floor(max_evaluations)&&max_evaluations>=0&&max_evaluations<=2147483647-p.grid.size());
 RefinedProfileInterval r;r.profile=p;r.cutoff=initial.cutoff;r.parameter_tolerance=parameter_tolerance;r.max_evaluations=static_cast<int>(max_evaluations);
 r.evaluations=r.lower_evaluations=r.upper_evaluations=0;r.lower_status=initial.lower_status;r.upper_status=initial.upper_status;
 r.lower_bracket=initial.lower_bracket;r.upper_bracket=initial.upper_bracket;r.complete=false;r.status=p.usable ? "incomplete" : p.status;r.sampled_components=initial.sampled_components;
 if(!p.usable)return r;
 for(int side:{0,1}){
  auto& bracket=side==0 ? r.lower_bracket : r.upper_bracket;
  auto& endpoint=side==0 ? r.lower : r.upper;auto& status=side==0 ? r.lower_status : r.upper_status;
  auto& count=side==0 ? r.lower_evaluations : r.upper_evaluations;
  if(!bracket)continue;
  double outer=(*bracket)[side==0 ? 0 : 1],inner=(*bracket)[side==0 ? 1 : 0];
  while(true){
   double lo=std::min(inner,outer),hi=std::max(inner,outer);bracket=Vector{lo,hi};
   double width=hi-lo,mid=std::isfinite(width) ? lo+width/2 : lo/2+hi/2;
   if(width<=parameter_tolerance){endpoint=mid;status="converged";break;}
   if(r.evaluations>=r.max_evaluations){status="evaluation_limit";break;}
   if(!(lo<mid&&mid<hi)){status="precision_limit";break;}
   auto sample=refit(mid);auto at=std::lower_bound(p.grid.begin(),p.grid.end(),mid)-p.grid.begin();
   Vector grid=p.grid,cost=p.nll;auto accepted=p.accepted;grid.insert(grid.begin()+at,mid);cost.insert(cost.begin()+at,sample.nll);accepted.insert(accepted.begin()+at,sample.accepted);
   p=likelihood_profile(grid,cost,accepted,p.reference_parameter,p.reference_nll,p.nll_tolerance);
   r.profile=p;++r.evaluations;++count;
   if(!p.usable){r.lower.reset();r.upper.reset();r.lower_status=r.upper_status=p.status;r.status=p.status;r.sampled_components=0;return r;}
   if(!p.valid[static_cast<std::size_t>(at)]){status="failed_refit";break;}
   if(p.delta_nll[static_cast<std::size_t>(at)]<=cutoff)inner=mid;else outer=mid;
  }
 }
 r.complete=r.lower.has_value()&&r.upper.has_value();r.status=r.complete ? "complete" : "incomplete";
 r.sampled_components=profile_likelihood_interval(p,cutoff).sampled_components;return r;
}

}
#endif
