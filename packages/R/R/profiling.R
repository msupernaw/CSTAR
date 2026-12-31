# Evaluated profiles and grid-based intervals; specs/profiling.md.
likelihood_profile <- function(grid,nll,accepted,reference_parameter,reference_nll,nll_tolerance=1e-8) {
 grid<-.fit_vector(grid)
 .obs_check(is.numeric(nll)&&!is.complex(nll)&&is.null(dim(nll))&&is.logical(accepted)&&is.null(dim(accepted))&&!anyNA(accepted)&&length(grid)==length(nll)&&length(grid)==length(accepted)&&length(grid)<=2147483647&&all(diff(grid)>0)&&!anyNA(nll)&&all(nll!=-Inf))
 nll<-as.double(nll);accepted<-as.logical(accepted);args<-.obs_finite(reference_parameter,reference_nll,nll_tolerance);ref<-args[1];base<-args[2];tol<-args[3];.obs_check(tol>=0&&ref %in% grid)
 valid<-accepted&is.finite(nll);delta<-rep(Inf,length(grid));better<-FALSE
 for(i in seq_along(grid)) if(valid[i]) {d<-.obs_finite(nll[i]-base)[1];better<-better||d< -tol;delta[i]<-max(0,d)}
 anchor<-which(grid==ref);anchor_ok<-valid[anchor]&&abs(nll[anchor]-base)<=tol;if(anchor_ok) delta[anchor]<-0
 status<-if(!anchor_ok) "invalid_anchor" else if(better) "better_minimum" else "ok"
 list(grid=grid,nll=nll,accepted=accepted,valid=valid,delta_nll=delta,reference_parameter=ref,reference_nll=base,nll_tolerance=tol,status=status,usable=status=="ok",failed_points=length(grid)-sum(valid),accepted_points=sum(valid))
}
profile_likelihood_interval <- function(profile,cutoff=1.920729410347062) {
 .obs_check(is.list(profile)&&all(c("grid","nll","accepted","reference_parameter","reference_nll","nll_tolerance") %in% names(profile)))
 p<-likelihood_profile(profile$grid,profile$nll,profile$accepted,profile$reference_parameter,profile$reference_nll,profile$nll_tolerance)
 cutoff<-.obs_finite(cutoff)[1];.obs_check(cutoff>0)
 result<-list(profile=p,cutoff=cutoff,lower=NULL,upper=NULL,lower_status="invalid_profile",upper_status="invalid_profile",lower_bracket=NULL,upper_bracket=NULL,complete=FALSE,status=p$status,sampled_components=0)
 if(!p$usable) return(result)
 inside<-p$valid&p$delta_nll<=cutoff;result$sampled_components<-sum(inside&c(TRUE,!head(inside,-1)));anchor<-which(p$grid==p$reference_parameter)
 for(side in c("lower","upper")) {
  direction<-if(side=="lower") -1 else 1;inner<-anchor;outer<-inner+direction;found<-FALSE
  while(outer>=1&&outer<=length(p$grid)) {
   if(!p$valid[outer]) {result[[paste0(side,"_status")]]<-"failed_refit";found<-TRUE;break}
   if(p$delta_nll[outer]>cutoff) {
    a<-p$grid[inner];b<-p$grid[outer];di<-p$delta_nll[inner];do<-p$delta_nll[outer];fraction<-(cutoff-di)/(do-di)
    value<-if(di==cutoff) a else .obs_finite(a*(1-fraction)+b*fraction)[1]
    result[[side]]<-value;result[[paste0(side,"_status")]]<-if(di==cutoff) "grid_point" else "interpolated";result[[paste0(side,"_bracket")]]<-sort(c(a,b));found<-TRUE;break
   }
   inner<-outer;outer<-outer+direction
  }
  if(!found) result[[paste0(side,"_status")]]<-"grid_limit"
 }
 result$complete<-!is.null(result$lower)&&!is.null(result$upper);result$status<-if(result$complete) "complete" else "incomplete";result
}
refine_profile_interval <- function(profile,refit,cutoff=1.920729410347062,parameter_tolerance=1e-6,max_evaluations=100) {
 initial<-profile_likelihood_interval(profile,cutoff);p<-initial$profile
 args<-.obs_finite(parameter_tolerance,max_evaluations);tolerance<-args[1];budget<-args[2]
 .obs_check(is.function(refit)&&tolerance>0&&budget==floor(budget)&&budget>=0&&budget<=2147483647-length(p$grid))
 result<-list(profile=p,cutoff=initial$cutoff,parameter_tolerance=tolerance,max_evaluations=budget,evaluations=0,
              lower_evaluations=0,upper_evaluations=0,lower=NULL,upper=NULL,lower_status=initial$lower_status,upper_status=initial$upper_status,
              lower_bracket=initial$lower_bracket,upper_bracket=initial$upper_bracket,complete=FALSE,
              status=if(p$usable) 'incomplete' else p$status,sampled_components=initial$sampled_components)
 if(!p$usable) return(result)
 for(side in c('lower','upper')) {
  bracket<-initial[[paste0(side,'_bracket')]];if(is.null(bracket)) next
  outer<-if(side=='lower') bracket[1] else bracket[2];inner<-if(side=='lower') bracket[2] else bracket[1]
  repeat {
   lo<-min(inner,outer);hi<-max(inner,outer);result[[paste0(side,'_bracket')]]<-c(lo,hi)
   width<-hi-lo;mid<-if(is.finite(width)) lo+width/2 else lo/2+hi/2
   if(width<=tolerance) {result[[side]]<-mid;result[[paste0(side,'_status')]]<-'converged';break}
   if(result$evaluations>=budget) {result[[paste0(side,'_status')]]<-'evaluation_limit';break}
   if(!(lo<mid&&mid<hi)) {result[[paste0(side,'_status')]]<-'precision_limit';break}
   sample<-refit(mid);.obs_check(is.list(sample)&&all(c('nll','accepted') %in% names(sample)))
   # Scalar and strict logical validation occurs before vector concatenation can coerce types.
   .obs_check(is.numeric(sample$nll)&&!is.complex(sample$nll)&&is.null(dim(sample$nll))&&length(sample$nll)==1&&
              is.logical(sample$accepted)&&is.null(dim(sample$accepted))&&length(sample$accepted)==1&&!is.na(sample$accepted))
   at<-findInterval(mid,p$grid)
   grid<-append(p$grid,mid,after=at);cost<-append(p$nll,sample$nll,after=at);accepted<-append(p$accepted,sample$accepted,after=at)
   p<-likelihood_profile(grid,cost,accepted,p$reference_parameter,p$reference_nll,p$nll_tolerance)
   result$profile<-p;result$evaluations<-result$evaluations+1;key<-paste0(side,'_evaluations');result[[key]]<-result[[key]]+1
   if(!p$usable) {
    result['lower']<-list(NULL);result['upper']<-list(NULL)
    result$lower_status<-result$upper_status<-p$status;result$status<-p$status;result$sampled_components<-0;return(result)
   }
   if(!p$valid[at+1]) {result[[paste0(side,'_status')]]<-'failed_refit';break}
   if(p$delta_nll[at+1]<=cutoff) inner<-mid else outer<-mid
  }
 }
 result$complete<-!is.null(result$lower)&&!is.null(result$upper);result$status<-if(result$complete) 'complete' else 'incomplete'
 result$sampled_components<-profile_likelihood_interval(p,cutoff)$sampled_components;result
}
