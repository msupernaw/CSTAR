source("packages/R/R/fit_diagnostics.R")
fit_check<-function(a,text) {
 if(text=="~") stopifnot(is.null(a)) else {
  bits<-strsplit(text,"|",fixed=TRUE)[[1]]
  if(all(bits %in% c("true","false"))) stopifnot(identical(as.logical(a),bits=="true")) else obs_close(a,obs_vec(text))
 }
}
fit_fn<-function(kind) switch(kind,quadratic=function(x) sum(seq_along(x)*(x-1)^2),coupled=function(x) (x[1]+2*x[2])^2+3*x[1],cubic=function(x) sum(x^3),infinite=function(x) Inf,function(x) sum(seq_along(x)*x))
for(pair in list(c("fit_gradient_checks.csv","fit_gradient_expected.csv"),c("fit_bounds.csv","fit_bounds_expected.csv"))) {
 values<-list();x<-obs_rows(pair[1])
 for(i in seq_len(nrow(x))) {
  r<-x[i,];call<-if(pair[1]=="fit_bounds.csv") function() parameter_bound_diagnostics(obs_vec(r$parameters),obs_vec(r$lower),obs_vec(r$upper),as.numeric(r$tolerance)) else function() check_gradient(obs_vec(r$analytic),obs_vec(r$numerical),as.numeric(r$absolute_tolerance),as.numeric(r$relative_tolerance))
  if(r$expected=="error") obs_error(call) else values[[r$case]]<-call()
 }
 x<-obs_rows(pair[2]);for(i in seq_len(nrow(x))) {r<-x[i,];fit_check(values[[r$case]][[r$field]],r$expected)}
}
x<-obs_rows("fit_finite_differences.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];f<-fit_fn(r[["function_name"]]);p<-obs_vec(r$parameters);call<-function() finite_difference_gradient(f,p,as.numeric(r$relative_step))
 if(r$expected_objective=="error") obs_error(call) else {v<-call();obs_close(v$objective,as.numeric(r$expected_objective));obs_close(v$gradient,obs_vec(r$expected_gradient),1e-7);obs_close(v$forward_steps,obs_vec(r$forward_steps),1e-15);obs_close(v$backward_steps,obs_vec(r$backward_steps),1e-15);stopifnot(v$evaluations==2*length(p)+1)}
}
values<-list();x<-obs_rows("fit_reports.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];obj<-assemble_objective(c("survey","ages"),obs_vec(r$contributions));g<-if(r$gradient=="~") NULL else obs_vec(r$gradient)
 call<-function() make_fit_result(c("q","midpoint"),c(.02,3),c(-3.9,0),obj,as.numeric(r$reported_objective),g,"test/backend",r$backend_status,"backend detail",as.numeric(r$iterations),as.numeric(r$evaluations),as.numeric(r$gradient_tolerance),as.numeric(r$objective_tolerance))
 if(r$expected=="error") obs_error(call) else {v<-call();stopifnot(identical(v$parameter_names,c("q","midpoint")),v$optimizer=="test/backend",v$message=="backend detail");v$objective_total<-v$objective$total;values[[r$case]]<-v}
}
x<-obs_rows("fit_reports_expected.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];if(r$field=="backend_status") stopifnot(values[[r$case]][[r$field]]==r$expected) else fit_check(values[[r$case]][[r$field]],r$expected)}
p<-c(2,1);count<-0;f<-function(x) {count<<-count+1;v<-sum(x*x);x[1]<-999;v};v<-finite_difference_gradient(f,p);obs_close(v$gradient,c(4,2),1e-7);stopifnot(count==5,identical(p,c(2,1)))
obs_error(function() finite_difference_gradient(1,1));obs_error(function() finite_difference_gradient(function(x) stop("callback failure"),1))
for(bad in list(TRUE,numeric(),1i,"1",NULL)) {obs_error(function() finite_difference_gradient(f,bad));obs_error(function() check_gradient(bad,0));obs_error(function() parameter_bound_diagnostics(0,bad,1))}
obj<-assemble_objective("data",2);obj$total<-999;p<-c(.02,3);g<-c(0,0);v<-make_fit_result(c("q","m"),p,c(-3.9,0),obj,2,g,"backend","converged","ok",-1,10)
stopifnot(v$converged,v$objective$total==2,obj$total==999);v$parameters[1]<-999;v$gradient[1]<-999;stopifnot(p[1]==.02,g[1]==0)
cat("Fit diagnostic references, callbacks, statuses and accounting checks passed\n")
