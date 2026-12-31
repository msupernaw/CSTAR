source("packages/R/R/profiling.R")
prof_flags<-function(x) if(x=="~") logical() else strsplit(x,"|",fixed=TRUE)[[1]]=="true"
prof_check<-function(a,s) {if(s=="~") stopifnot(is.null(a)) else {v<-strsplit(s,"|",fixed=TRUE)[[1]];if(all(v %in% c("true","false"))) stopifnot(identical(as.logical(a),v=="true")) else obs_close(a,obs_vec(s))}}
profiles<-intervals<-list();x<-obs_rows("profiling_cases.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];args<-list(obs_vec(r$grid),obs_vec(r$nll),prof_flags(r$accepted),as.numeric(r$reference_parameter),as.numeric(r$reference_nll),as.numeric(r$nll_tolerance))
 if(r$expected_status=="error") obs_error(function() do.call(likelihood_profile,args)) else {
  p<-do.call(likelihood_profile,args);stopifnot(p$status==r$expected_status);profiles[[r$case]]<-p;v<-profile_likelihood_interval(p,as.numeric(r$cutoff));intervals[[r$case]]<-v;stopifnot(identical(v$profile,p))
 }
}
for(file in c("profiling_profile_expected.csv","profiling_interval_expected.csv")) {
 values<-if(file=="profiling_profile_expected.csv") profiles else intervals;x<-obs_rows(file)
 for(i in seq_len(nrow(x))) {r<-x[i,];v<-values[[r$case]][[r$field]];if(r$field %in% c("status","lower_status","upper_status")) stopifnot(v==r$expected) else prof_check(v,r$expected)}
}
grid<-c(-1,0,.5,1,1.5,2,3);eta<-2-(grid-1)/3;cost<-7+(4*(grid-1)^2+2*(grid-1)*(eta-2)+3*(eta-2)^2)/2
stopifnot(all(cost<=7+2*(grid-1)^2+1e-12));obs_close((grid-1)+3*(eta-2),rep(0,length(grid)))
p<-likelihood_profile(grid,cost,rep(TRUE,length(grid)),1,7);v<-profile_likelihood_interval(p,11/24);obs_close(v$lower,.5);obs_close(v$upper,1.5)
shifted<-profile_likelihood_interval(likelihood_profile(grid,cost+1000,rep(TRUE,length(grid)),1,1007),11/24);obs_close(shifted$lower,v$lower);obs_close(shifted$upper,v$upper)
p$delta_nll[]<-999;p$status<-"fake";obs_close(profile_likelihood_interval(p,11/24)$lower,.5);v$profile$grid[1]<--999;stopifnot(grid[1]==-1,p$grid[1]==-1)
for(cutoff in c(0,-1,Inf,NaN)) obs_error(function() profile_likelihood_interval(p,cutoff))
for(bad in list(1,NULL,"true")) obs_error(function() likelihood_profile(0,0,bad,0,0))
cat("Profile references, nuisance minimization, gaps and interval checks passed\n")
