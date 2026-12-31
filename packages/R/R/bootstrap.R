# Supplied-fit bootstrap summaries, no RNG/optimizer; specs/bootstrap.md.
bootstrap_interval <- function(estimate,replicate_estimates,accepted,confidence=.95,method='percentile') {
 args<-.obs_finite(estimate,confidence);point<-args[1];level<-args[2]
 .obs_check(level>0&&level<1&&is.character(method)&&length(method)==1&&!is.na(method)&&method %in% c('percentile','basic'))
 values<-replicate_estimates;flags<-accepted
 .obs_check(is.numeric(values)&&!is.complex(values)&&is.null(dim(values))&&is.logical(flags)&&is.null(dim(flags))&&!anyNA(flags)&&length(values)>0&&length(values)==length(flags)&&length(values)<=2147483647)
 .obs_check(all(is.finite(values)|(is.na(values)&!flags)))
 values<-as.double(values);flags<-as.logical(flags);successful<-values[flags];n<-length(successful)
 result<-list(estimate=point,replicate_estimates=values,accepted=flags,successful_estimates=successful,attempted=length(values),successful=n,failed=length(values)-n,confidence=level,method=method,
              bootstrap_mean=NULL,bias=NULL,standard_error=NULL,bias_mc_standard_error=NULL,lower=NULL,upper=NULL,status='insufficient_success',usable=FALSE)
 if(n==0) return(result)
 peak<-max(abs(successful));scaled<-if(peak>0) successful/peak else rep(0,n)
 total<-.obs_sum(successful);mean<-if(is.finite(total)) total/n else .obs_sum(successful/n)
 if(!is.finite(mean)) mean<-(.obs_sum(scaled)/n)*peak
 center<-if(peak>0) mean/peak else 0
 stats<-.obs_finite(mean,mean-point);result$bootstrap_mean<-stats[1];result$bias<-stats[2]
 if(n<2) return(result)
 sd<-.obs_finite(peak*sqrt(.obs_sum((scaled-center)^2)/(n-1)))[1]
 ordered<-sort(successful);tail<-(1-level)/2;h<-(n-1)*tail;index<-floor(h)+1;fraction<-h-floor(h)
 quantile<-function(sequence) .obs_finite(sequence[index]*(1-fraction)+sequence[index+1]*fraction)[1]
 lower<-quantile(ordered);upper<-quantile(rev(ordered))
 if(method=='basic') {bounds<-.obs_finite(point+(point-upper),point+(point-lower));lower<-bounds[1];upper<-bounds[2]}
 result$standard_error<-sd;result$bias_mc_standard_error<-sd/sqrt(n);result$lower<-lower;result$upper<-upper
 result$status<-if(n==length(values)) 'ok' else 'partial';result$usable<-TRUE;result
}
