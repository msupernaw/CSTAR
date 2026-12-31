# Supplied-fit bootstrap summaries, no RNG/optimizer; specs/bootstrap.md.
function bootstrap_interval(estimate,replicate_estimates,accepted,confidence=.95,method="percentile")
 point,level=_obs_finite(estimate,confidence)
 _obs_check(0<level<1&&method isa AbstractString&&method in ("percentile","basic"))
 _obs_check(replicate_estimates isa AbstractVector&&accepted isa AbstractVector&&0<length(replicate_estimates)==length(accepted)<=2147483647)
 _obs_check(all(v->v isa Real&&!(v isa Bool),replicate_estimates)&&all(v->v isa Bool,accepted))
 values=Float64.(replicate_estimates);flags=collect(accepted)
 _obs_check(all(isfinite(v)||(isnan(v)&&!a) for (v,a) in zip(values,flags)))
 successful=values[flags];n=length(successful)
 result=(estimate=point,replicate_estimates=values,accepted=flags,successful_estimates=successful,attempted=length(values),successful=n,failed=length(values)-n,confidence=level,method=String(method),
         bootstrap_mean=nothing,bias=nothing,standard_error=nothing,bias_mc_standard_error=nothing,lower=nothing,upper=nothing,status="insufficient_success",usable=false)
 n==0&&return result
 peak=maximum(abs,successful);scaled=peak>0 ? successful./peak : zeros(n)
 total=_obs_sum(successful);mean=isfinite(total) ? total/n : _obs_sum(successful./n)
 !isfinite(mean)&&(mean=(_obs_sum(scaled)/n)*peak)
 center=peak>0 ? mean/peak : 0.0
 bootmean,bias=_obs_finite(mean,mean-point);result=(;result...,bootstrap_mean=bootmean,bias=bias)
 n<2&&return result
 sd,=_obs_finite(peak*sqrt(_obs_sum((scaled.-center).^2)/(n-1)))
 ordered=sort(successful);tail=(1-level)/2;h=(n-1)*tail;index=floor(Int,h)+1;fraction=h-floor(h)
 quantile(sequence)=_obs_finite(sequence[index]*(1-fraction)+sequence[index+1]*fraction)[1]
 lower=quantile(ordered);upper=quantile(reverse(ordered))
 if method=="basic";lower,upper=_obs_finite(point+(point-upper),point+(point-lower));end
 return (;result...,standard_error=sd,bias_mc_standard_error=sd/sqrt(n),lower=lower,upper=upper,status=n==length(values) ? "ok" : "partial",usable=true)
end
