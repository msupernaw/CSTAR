source('packages/R/R/bootstrap.R')
# Parse the mantissa separately: this host's R parser loses precision for some e-300 strings.
boot_vec<-function(text) {
 if(text=='~') return(numeric())
 vapply(strsplit(text,'|',fixed=TRUE)[[1]],function(s) {
  p<-strsplit(tolower(s),'e',fixed=TRUE)[[1]]
  if(length(p)==2) as.numeric(p[1])*10^as.numeric(p[2]) else as.numeric(s)
 },numeric(1),USE.NAMES=FALSE)
}
boot_close<-function(a,b) {
 stopifnot(length(a)==length(b));missing<-is.na(b);stopifnot(all(is.na(a[missing])),!anyNA(a[!missing]))
 a<-a[!missing];b<-b[!missing];stopifnot(all(abs(a-b)<=ifelse(b==0,1e-14,1e-11*abs(b))))
}
results<-list();cases<-obs_rows('bootstrap_cases.csv')
for(i in seq_len(nrow(cases))) {
 r<-cases[i,];args<-list(as.numeric(r$estimate),obs_vec(r$replicate_estimates),prof_flags(r$accepted),as.numeric(r$confidence),r$method)
 if(r$expected_status=='error') obs_error(function() do.call(bootstrap_interval,args)) else {v<-do.call(bootstrap_interval,args);stopifnot(v$status==r$expected_status);results[[r$case]]<-v}
}
expected<-obs_rows('bootstrap_expected.csv')
for(i in seq_len(nrow(expected))) {
 r<-expected[i,];v<-results[[r$case]][[r$field]];s<-r$expected
 if(s=='~') stopifnot(is.null(v)||length(v)==0) else if(r$field %in% c('method','status')) stopifnot(v==s) else {
  e<-strsplit(s,'|',fixed=TRUE)[[1]];if(all(e %in% c('true','false'))) stopifnot(identical(as.logical(v),e=='true')) else boot_close(v,boot_vec(s))
 }
}
values<-c(0,1,2,4,9);flags<-rep(TRUE,5)
for(method in c('percentile','basic')) {
 a<-bootstrap_interval(3,values,flags,.95,method);b<-bootstrap_interval(3,rev(values),flags,.95,method)
 for(field in c('bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper')) boot_close(a[[field]],b[[field]])
 shifted<-bootstrap_interval(10,values+7,flags,.95,method);boot_close(shifted$lower,a$lower+7);boot_close(shifted$upper,a$upper+7);boot_close(shifted$bias,a$bias);boot_close(shifted$standard_error,a$standard_error)
 reflected<-bootstrap_interval(-6,-2*values,flags,.95,method);boot_close(reflected$lower,-2*a$upper);boot_close(reflected$upper,-2*a$lower);boot_close(reflected$bias,-2*a$bias);boot_close(reflected$standard_error,2*a$standard_error)
 q<-quantile(values,c(.025,.975),type=7,names=FALSE);if(method=='percentile') boot_close(c(a$lower,a$upper),q)
 a$replicate_estimates[1]<-999;a$successful_estimates[1]<-999;a$accepted[1]<-FALSE;stopifnot(identical(values,c(0,1,2,4,9)),all(flags))
}
obs_error(function() bootstrap_interval(TRUE,c(0,1),c(TRUE,TRUE)));obs_error(function() bootstrap_interval(0,c(TRUE,FALSE),c(TRUE,TRUE)))
obs_error(function() bootstrap_interval(0,c(0,1),c(1,1)));obs_error(function() bootstrap_interval(0,c(0,1),c(TRUE,TRUE),TRUE))
stopifnot(bootstrap_interval(0,c(NA_real_,0,1),c(FALSE,TRUE,TRUE))$status=='partial')
cat('Bootstrap references, invariances, quantiles, failures and types passed\n')
