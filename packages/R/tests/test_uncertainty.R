source("packages/R/R/uncertainty.R")
unc_mat<-function(s) {
 if(s %in% c("~","")) return(matrix(numeric(),0,0))
 rows<-lapply(strsplit(s,";",fixed=TRUE)[[1]],obs_vec)
 if(length(unique(lengths(rows)))!=1) return(rows)
 do.call(rbind,rows)
}
unc_flat<-function(x) if(is.matrix(x)) as.vector(t(x)) else x
unc_check<-function(a,s) {if(s=="~") stopifnot(is.null(a)) else if(s %in% c("true","false")) stopifnot(a==(s=="true")) else obs_close(unc_flat(a),obs_vec(gsub(";","|",s,fixed=TRUE)),1e-323)}
unc_gradient<-function(kind) switch(kind,quadratic=function(x) c(4*x[1]+x[2],x[1]+3*x[2]),nonsymmetric=function(x) c(x[1]+2*x[2],3*x[1]+x[2]),cubic=function(x) 3*x*x,wrong=function(x) 0,nonfinite=function(x) rep(Inf,length(x)),function(x) rep(0,length(x)))
values<-list();x<-obs_rows("uncertainty_covariance.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];args<-c(list(unc_mat(r$hessian)),unname(lapply(r[c("symmetry_tolerance","pivot_tolerance","condition_limit","residual_tolerance")],as.numeric)));fn<-function() do.call(covariance_from_hessian,args)
 if(r$expected_status=="error") obs_error(fn) else {v<-fn();stopifnot(v$status==r$expected_status);values[[r$case]]<-v;if(v$success) stopifnot(v$inverse_residual<=v$residual_tolerance,v$scaled_condition<=v$condition_limit,v$minimum_scaled_pivot>v$pivot_tolerance)}
}
x<-obs_rows("uncertainty_covariance_expected.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];if(r$field=="status") stopifnot(values[[r$case]][[r$field]]==r$expected) else unc_check(values[[r$case]][[r$field]],r$expected)}
values<-list();x<-obs_rows("uncertainty_delta.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];fn<-function() delta_method_covariance(unc_mat(r$covariance),unc_mat(r$jacobian));if(r$expected=="error") obs_error(fn) else values[[r$case]]<-fn()}
x<-obs_rows("uncertainty_delta_expected.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];unc_check(values[[r$case]][[r$field]],r$expected)}
x<-obs_rows("uncertainty_wald.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];fn<-function() wald_intervals(obs_vec(r$estimates),obs_vec(r$standard_errors),as.numeric(r$critical_value));if(r$expected_lower=="error") obs_error(fn) else {v<-fn();unc_check(v$lower,r$expected_lower);unc_check(v$upper,r$expected_upper)}}
x<-obs_rows("uncertainty_hessian.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];p<-obs_vec(r$parameters);fn<-function() finite_difference_hessian(unc_gradient(r$function_name),p,as.numeric(r$relative_step))
 if(r$expected=="error") obs_error(fn) else {v<-fn();obs_close(unc_flat(v$raw_hessian),unc_flat(unc_mat(r$raw_hessian)),1e-7);obs_close(v$gradient,obs_vec(r$gradient));stopifnot(v$symmetry_passed==(r$expected=="valid"),v$evaluations==2*length(p)+1);if(!v$symmetry_passed) stopifnot(covariance_from_hessian(v$raw_hessian)$status=="not_symmetric")}
}
h<-rbind(c(4,1),c(1,3));r<-covariance_from_hessian(h);obs_close(unc_flat(h %*% r$covariance),c(1,0,0,1));obs_close(unc_flat(r$covariance),unc_flat(solve(h)))
for(scale in c(.01,100)) obs_close(unc_flat(covariance_from_hessian(h*scale)$covariance),unc_flat(r$covariance/scale))
obs_close(unc_flat(delta_method_covariance(r$covariance,diag(2))$covariance),unc_flat(r$covariance))
if(r$inverse_residual>0) stopifnot(covariance_from_hessian(h,residual_tolerance=r$inverse_residual/2)$status=="inaccurate_inverse")
p<-c(2,-1);count<-0;g<-function(x) {count<<-count+1;v<-c(4*x[1]+x[2],x[1]+3*x[2]);x[1]<-999;v};v<-finite_difference_hessian(g,p);stopifnot(count==5,identical(p,c(2,-1)));v$hessian[1,1]<-999;stopifnot(v$raw_hessian[1,1]!=999)
for(bad in list(TRUE,1i,"1",NULL)) {obs_error(function() covariance_from_hessian(matrix(bad,1,1)));obs_error(function() finite_difference_hessian(g,bad));obs_error(function() wald_intervals(0,bad))}
cat("Uncertainty references, failure statuses, inverse and delta checks passed\n")
