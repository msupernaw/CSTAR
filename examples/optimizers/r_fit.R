# Rscript examples/optimizers/r_fit.R from root. Uses stats::optim only in this example.
for(file in c("growth","life_history","selectivity","population","observations","ageing_error","estimation","fit_diagnostics","uncertainty","profiling","bootstrap")) source(file.path("packages/R/R",paste0(file,".R")))
verify_box_optimum <- function() {
 objective<-function(x) (x[1]+1)^2+(x[2]-3)^2+4
 gradient<-function(x) c(2*(x[1]+1),2*(x[2]-3))
 fit<-optim(c(1,0),objective,gradient,method="L-BFGS-B",lower=c(0,-2),upper=c(2,1))
 stopifnot(fit$convergence==0)
 point<-c(fit$par,2);g<-c(gradient(fit$par),-4)
 diagnostic<-box_gradient_diagnostics(point,g,c(0,-2,2),c(2,1,2))
 stopifnot(diagnostic$stationary,diagnostic$gradient_inf_norm==4,diagnostic$kkt_inf_norm==0,all(abs(point-c(0,1,2))<1e-10))
 print(list(box_optimum=point,raw_gradient=diagnostic$gradient_inf_norm,kkt_residual=diagnostic$kkt_inf_norm))
}
verify_box_optimum()
run_optimizer_example <- function() {
 data<-read.csv("tests/fixtures/optimizer_recovery.csv");starts<-read.csv("tests/fixtures/optimizer_starts.csv")
 physical<-function(u) c(positive_transform(u[1]),bounded_transform(u[2],.5,5.5),positive_transform(u[3]))
 objective<-function(u,observations=data) {
  p<-physical(u);q<-p[1];m<-p[2];mort<-p[3];s<-vapply(c(2,4),function(a) selectivity_logistic(a,m,log(3)),numeric(1));labels<-character();terms<-numeric()
  for(i in seq_len(nrow(observations))) {
   survey<-survey_index(c(100,100),c(mort,mort),s,c(1,1),observations$time[i],q)
   probs<-observed_age_composition(survey$vulnerable_numbers_at_age,rbind(c(.9,.1),c(.1,.9)))
   labels<-c(labels,paste0("index_",i),paste0("ages_",i));terms<-c(terms,normal_nll(observations$observed_index[i],survey$expected_index,observations$sd[i]),multinomial_nll(c(observations$count_1[i],observations$count_2[i]),probs))
  }
  assemble_objective(labels,terms)
 }
 gradient<-function(u,observations=data) {
  p<-physical(u);q<-p[1];m<-p[2];mort<-p[3];k<-log(3);s<-vapply(c(2,4),function(a) selectivity_logistic(a,m,k),numeric(1));ds<--k*s*(1-s);total<-sum(s);dt<-sum(ds);chain<-(m-.5)*(5.5-m)/5
  prob<-.1+.8*s[1]/total;dp<-.8*(ds[1]*total-s[1]*dt)/total^2*chain;g<-numeric(3)
  for(i in seq_len(nrow(observations))) {
   t<-observations$time[i];pred<-q*100*exp(-mort*t)*total;factor<-(pred-observations$observed_index[i])/observations$sd[i]^2
   g<-g+c(factor*pred,factor*pred*dt/total*chain+(-observations$count_1[i]/prob+observations$count_2[i]/(1-prob))*dp,factor*(-mort*t*pred))
  }
  g
 }
 uncertainty_summary<-function(report) {
  point<-report$optimizer_parameters;numerical<-finite_difference_hessian(gradient,point);stopifnot(numerical$symmetry_passed)
  curvature<-covariance_from_hessian(numerical$raw_hessian);stopifnot(curvature$success)
  physical_params<-report$parameters;J<-diag(c(physical_params[1],(physical_params[2]-.5)*(5.5-physical_params[2])/5,physical_params[3]))
  transformed<-delta_method_covariance(curvature$covariance,J);intervals<-wald_intervals(point,curvature$standard_errors)
  lo<-physical(intervals$lower);hi<-physical(intervals$upper);stopifnot(all(lo<physical_params & physical_params<hi))
  refs<-read.csv("tests/fixtures/uncertainty_optimizer_expected.csv",colClasses="character")
  values<-list(hessian=numerical$hessian,covariance=curvature$covariance,standard_errors=curvature$standard_errors,physical_covariance=transformed$covariance,physical_standard_errors=transformed$standard_errors)
  for(k in seq_len(nrow(refs))) {
   actual<-values[[refs$field[k]]];if(is.matrix(actual)) actual<-as.vector(t(actual))
   expected<-as.numeric(strsplit(gsub(";","|",refs$expected[k],fixed=TRUE),"|",fixed=TRUE)[[1]])
   stopifnot(all(abs(actual-expected)<=1e-7+1e-4*abs(expected)))
  }
  print(list(physical_se=transformed$standard_errors,transformed_intervals=cbind(lo,hi)))
  invisible(list(curvature=curvature,physical=transformed,working_intervals=intervals))
 }
 profile_summary<-function(reference) {
  nominal<-read.csv("tests/fixtures/profiling_optimizer_grid.csv");refs<-read.csv("tests/fixtures/profiling_optimizer_expected.csv",colClasses="character");expected<-setNames(as.numeric(refs$expected),refs$field)
  ref<-reference$parameters[2];grid<-sort(unique(c(nominal$parameter,ref)))
  refit<-function(value,maxit=500,pgtol=1e-8) {
   fixed<-inverse_bounded_transform(value,.5,5.5);embed<-function(free) c(free[1],fixed,free[2]);ng<-function(free) gradient(embed(free))[c(1,3)]
   fit<-stats::optim(reference$optimizer_parameters[c(1,3)],function(free) objective(embed(free))$total,gr=ng,method="L-BFGS-B",lower=c(-7,-4),upper=c(-1,0),control=list(maxit=maxit,factr=1000,pgtol=pgtol))
   full<-embed(fit$par);converted<-physical(full);stopifnot(abs(converted[2]-value)<1e-12)
   status<-if(fit$convergence==0) "converged" else if(fit$convergence==1) "iteration_limit" else "failed"
   message<-paste0("code=",fit$convergence,if(is.null(fit$message)) "" else paste0("; ",fit$message))
   make_fit_result(c("catchability","mortality"),converted[c(1,3)],fit$par,objective(full),fit$value,ng(fit$par),"stats::optim/L-BFGS-B (nuisance)",status,message,-1,unname(fit$counts[["function"]]),1e-4)
  }
  costs<-numeric(length(grid));accepted<-logical(length(grid));nuisance_reports<-vector("list",length(grid))
  for(k in seq_along(grid)) {
   if(grid[k]==ref) {costs[k]<-reference$objective$total;accepted[k]<-reference$converged} else {r<-refit(grid[k]);costs[k]<-r$objective$total;accepted[k]<-r$converged;nuisance_reports[[k]]<-r}
  }
  if(any(!accepted)) print(lapply(which(!accepted),function(k) list(parameter=grid[k],status=nuisance_reports[[k]]$backend_status,gradient=nuisance_reports[[k]]$gradient_inf_norm,message=nuisance_reports[[k]]$message)))
  profile<-likelihood_profile(grid,costs,accepted,ref,reference$objective$total,1e-7);stopifnot(profile$usable)
  interval<-profile_likelihood_interval(profile,expected[["cutoff"]]);stopifnot(interval$complete,interval$sampled_components==1,
    abs(interval$lower-expected[["lower_grid"]])<1e-5,abs(interval$upper-expected[["upper_grid"]])<1e-5,
    abs(interval$lower-expected[["lower_exact"]])<5e-4,abs(interval$upper-expected[["upper_exact"]])<5e-4,
    all(abs(profile$delta_nll[match(nominal$parameter,grid)][profile$valid[match(nominal$parameter,grid)]]-nominal$expected_delta_nll[profile$valid[match(nominal$parameter,grid)]])<1e-5))
  adaptive_reports<-list()
  qualified_refit<-function(value) {
   report<-refit(value,pgtol=1e-6);adaptive_reports[[length(adaptive_reports)+1]]<<-list(parameter=value,report=report)
   list(nll=report$objective$total,accepted=report$converged)
  }
  refined<-refine_profile_interval(profile,qualified_refit,expected[["cutoff"]],1e-6,100)
  stopifnot(refined$complete,refined$evaluations==length(adaptive_reports),refined$evaluations<=100)
  for(side in c("lower","upper")) {
   b<-refined[[paste0(side,"_bracket")]]
   stopifnot(abs(refined[[side]]-expected[[paste0(side,"_exact")]])<1e-6,b[2]-b[1]<=1e-6)
  }
  print(list(refined_midpoint=c(refined$lower,refined$upper),new_nuisance_refits=refined$evaluations))
  gap<-which.min(abs(grid-2.9));limited<-refit(grid[gap],maxit=1);stopifnot(!limited$converged)
  incomplete_cost<-costs;incomplete_flags<-accepted;incomplete_cost[gap]<-limited$objective$total;incomplete_flags[gap]<-limited$converged
  blocked<-profile_likelihood_interval(likelihood_profile(grid,incomplete_cost,incomplete_flags,ref,reference$objective$total,1e-7),expected[["cutoff"]])
  stopifnot(!blocked$complete,is.null(blocked$lower),blocked$lower_status=="failed_refit")
  print(list(midpoint_profile=c(interval$lower,interval$upper),exact=c(expected[["lower_exact"]],expected[["upper_exact"]]),rejected_points=profile$failed_points,failed_refit_check=blocked$lower_status))
  invisible(list(profile=profile,interval=interval,nuisance_reports=nuisance_reports,blocked=blocked,refined=refined,adaptive_reports=adaptive_reports))
 }
 bootstrap_refit<-function(observations,start,maxit=500) {
  fn<-function(u) objective(u,observations)$total;gr<-function(u) gradient(u,observations)
  fit<-stats::optim(start,fn,gr,method="L-BFGS-B",lower=c(-7,-3,-4),upper=c(-1,3,0),control=list(maxit=maxit,factr=1000,pgtol=1e-6))
  status<-if(fit$convergence==0) "converged" else if(fit$convergence==1) "iteration_limit" else "failed"
  message<-paste0("code=",fit$convergence,if(is.null(fit$message)) "" else paste0("; ",fit$message))
  report<-make_fit_result(c("catchability","midpoint","mortality"),physical(fit$par),fit$par,objective(fit$par,observations),fit$value,gr(fit$par),"stats::optim/L-BFGS-B (bootstrap)",status,message,-1,unname(fit$counts[["function"]]),1e-4)
  box<-box_gradient_diagnostics(report$optimizer_parameters,report$gradient,c(-7,-3,-4),c(-1,3,0),1e-4)
  list(report=report,box=box,accepted=report$backend_status=="converged"&&report$objective_consistent&&box$stationary)
 }
 bootstrap_summary<-function(reference) {
  stopifnot(reference$converged)
  settings<-read.csv("tests/fixtures/optimizer_bootstrap_settings.csv");draws<-read.csv("tests/fixtures/optimizer_bootstrap_data.csv");oracle<-read.csv("tests/fixtures/optimizer_bootstrap_fit_expected.csv");full_summary<-read.csv("tests/fixtures/optimizer_bootstrap_summary_expected.csv")
  tolerances<-c(2e-7,2e-5,2e-5);names<-c("catchability","midpoint","mortality");datasets<-bootstrap_reports<-vector("list",settings$replicates)
  parameters<-reference$parameters;selection<-vapply(c(2,4),function(a) selectivity_logistic(a,parameters[2],log(3)),numeric(1));prob<-.1+.8*selection[1]/sum(selection)
  for(index in seq_len(settings$replicates)) {
   d<-draws[draws$replicate==index,];observations<-data;stopifnot(nrow(d)==5)
   for(i in 1:5) {
    n<-data$count_1[i]+data$count_2[i];u<-d$composition_uniform[i];stopifnot(d$survey[i]==i,d$time[i]==data$time[i],d$sd[i]==data$sd[i],d$sample_size[i]==n,u>0,u<1)
    mass<-(1-prob)^n;cdf<-mass;k<-0
    while(u>cdf&&k<n) {k<-k+1;mass<-mass*(n-k+1)/k*prob/(1-prob);cdf<-cdf+mass}
    predicted<-survey_index(c(100,100),rep(parameters[3],2),selection,c(1,1),data$time[i],parameters[1])$expected_index
    observed<-predicted+data$sd[i]*d$normal_z[i];stopifnot(abs(observed-d$expected_index[i])<1e-6,k==d$count_1[i],n-k==d$count_2[i])
    observations$observed_index[i]<-observed;observations$count_1[i]<-k;observations$count_2[i]<-n-k
   }
   datasets[[index]]<-observations
   if(index %in% c(1,100,199)||oracle$mortality_at_lower_bound[index]==1) stopifnot(check_gradient(gradient(reference$optimizer_parameters,observations),finite_difference_gradient(function(u) objective(u,observations)$total,reference$optimizer_parameters)$gradient)$passed)
   fitted<-bootstrap_refit(observations,reference$optimizer_parameters);bootstrap_reports[[index]]<-fitted
   if(fitted$accepted) {
    expected<-as.numeric(unlist(oracle[index,names],use.names=FALSE));stopifnot(all(abs(fitted$report$parameters-expected)<=tolerances))
    u<-c(log(expected[1]),inverse_bounded_transform(expected[2],.5,5.5),log(expected[3]));cost<-objective(u,observations)$total
    stopifnot(abs(cost-oracle$objective[index])<1e-5,abs(fitted$report$objective$total-cost)<1e-6)
   } else print(list(rejected_bootstrap=index,status=fitted$report$backend_status,message=fitted$report$message,kkt=fitted$box$kkt_inf_norm))
  }
  flags<-vapply(bootstrap_reports,function(r) r$accepted,logical(1));stopifnot(length(flags)==199,sum(flags)>=2);summaries<-list()
  for(j in 1:3) for(method in c("percentile","basic")) {
   raw<-vapply(bootstrap_reports,function(r) r$report$parameters[j],numeric(1));answer<-bootstrap_interval(parameters[j],raw,flags,settings$confidence,method)
   conditional<-bootstrap_interval(parameters[j],oracle[[names[j]]],flags,settings$confidence,method)
   fields<-c("bootstrap_mean","bias","standard_error","bias_mc_standard_error","lower","upper")
   for(field in fields) stopifnot(abs(answer[[field]]-conditional[[field]])<2*tolerances[j])
   if(all(flags)) {r<-full_summary[full_summary$parameter==j & full_summary$method==as.numeric(method=="basic"),];for(field in fields) stopifnot(abs(answer[[field]]-r[[field]])<2*tolerances[j])}
   summaries[[paste(names[j],method,sep="|")]]<-answer
   print(list(bootstrap_parameter=names[j],method=method,interval=c(answer$lower,answer$upper),bias=answer$bias,SE=answer$standard_error,bias_MC_SE=answer$bias_mc_standard_error,successful=answer$successful,failed=answer$failed))
  }
  limited<-bootstrap_refit(datasets[[1]],reference$optimizer_parameters,1);stopifnot(!limited$accepted,limited$report$backend_status!="converged")
  for(j in 1:3) {
   raw<-c(vapply(bootstrap_reports,function(r) r$report$parameters[j],numeric(1)),limited$report$parameters[j]);augmented<-bootstrap_interval(parameters[j],raw,c(flags,FALSE))
   answer<-summaries[[paste(names[j],"percentile",sep="|")]];stopifnot(augmented$failed==199-sum(flags)+1,augmented$successful==sum(flags),augmented$lower==answer$lower,augmented$upper==answer$upper)
  }
  stress_data<-data;stress_data$observed_index[]<-2;stress<-bootstrap_refit(stress_data,reference$optimizer_parameters);stress_expected<-read.csv("tests/fixtures/optimizer_bootstrap_bound_expected.csv")
  stopifnot(stress$accepted,stress$box$active_lower[3],!stress$report$gradient_small,all(abs(stress$report$parameters-as.numeric(unlist(stress_expected[1,names],use.names=FALSE)))<tolerances),abs(stress$report$objective$total-stress_expected$objective)<1e-6)
  source<-list(report=reference,box=box_gradient_diagnostics(reference$optimizer_parameters,reference$gradient,c(-7,-3,-4),c(-1,3,0),1e-4),accepted=TRUE)
  records<-c(list(list(kind="reference",replicate=0,value=source)),lapply(seq_along(bootstrap_reports),function(i) list(kind="bootstrap",replicate=i,value=bootstrap_reports[[i]])),list(list(kind="limited_replay",replicate=1,value=limited),list(kind="boundary_stress",replicate=0,value=stress)))
  output<-do.call(rbind,lapply(records,function(item) {
   v<-item$value;r<-v$report;b<-v$box
   data.frame(kind=item$kind,replicate=item$replicate,accepted=v$accepted,backend_status=r$backend_status,message=r$message,objective_consistent=r$objective_consistent,gradient_inf_norm=r$gradient_inf_norm,kkt_inf_norm=b$kkt_inf_norm,active_bounds=any(b$active_lower|b$active_upper),catchability=r$parameters[1],midpoint=r$parameters[2],mortality=r$parameters[3],objective=r$objective$total,iterations=r$iterations,evaluations=r$evaluations,log_catchability=r$optimizer_parameters[1],midpoint_coordinate=r$optimizer_parameters[2],log_mortality=r$optimizer_parameters[3],objective_components=paste(paste(r$objective$names,format(r$objective$weighted_contributions,digits=17),sep="="),collapse="|"),raw_gradient_converged=r$converged,gradient_log_catchability=r$gradient[1],gradient_midpoint_coordinate=r$gradient[2],gradient_log_mortality=r$gradient[3],reported_objective=r$reported_objective,optimizer=r$optimizer,stringsAsFactors=FALSE)
  }))
  for(column in colnames(output)) if(is.numeric(output[[column]])) output[[column]]<-sprintf("%.17g",output[[column]])
  dir.create("build/examples",recursive=TRUE,showWarnings=FALSE);write.csv(output,"build/examples/bootstrap-r.csv",row.names=FALSE)
  print(list(bootstrap_accepted=sum(flags),attempted=199,limited_replay=limited$report$backend_status,boundary_stress_accepted=stress$accepted,reports="build/examples/bootstrap-r.csv"))
  invisible(list(reports=bootstrap_reports,summaries=summaries,limited=limited,stress=stress))
 }
 scalar<-function(u) objective(u)$total;lower<-c(-7,-3,-4);upper<-c(-1,3,0);reports<-list()
 for(i in seq_len(nrow(starts))) {
  start<-c(inverse_positive_transform(starts$catchability[i]),inverse_bounded_transform(starts$midpoint[i],.5,5.5),inverse_positive_transform(starts$mortality[i]))
  stopifnot(check_gradient(gradient(start),finite_difference_gradient(scalar,start)$gradient)$passed)
  fit<-stats::optim(start,scalar,gr=gradient,method="L-BFGS-B",lower=lower,upper=upper,control=list(maxit=500,factr=1000,pgtol=1e-8))
  status<-if(fit$convergence==0) "converged" else if(fit$convergence==1) "iteration_limit" else "failed"
  message<-paste0("code=",fit$convergence,if(is.null(fit$message)) "" else paste0("; ",fit$message))
  report<-make_fit_result(c("catchability","midpoint","mortality"),physical(fit$par),fit$par,objective(fit$par),fit$value,gradient(fit$par),"stats::optim/L-BFGS-B",status,message,-1,unname(fit$counts[["function"]]),1e-4)
  stopifnot(report$converged,all(abs(report$parameters-c(.02,3,.2))<c(1e-6,1e-4,1e-4)),check_gradient(gradient(fit$par),finite_difference_gradient(scalar,fit$par)$gradient)$passed,
            !parameter_bound_diagnostics(report$parameters,c(0,.5,0),c(Inf,5.5,Inf))$any_near_boundary)
  uncertainty_summary(report)
  reports[[i]]<-report;print(list(start=i,parameters=report$parameters,total=report$objective$total,gradient=report$gradient_inf_norm,converged=report$converged))
 }
 reference<-reports[[which.min(vapply(reports,function(r) r$objective$total,numeric(1)))]]
 profile_summary(reference)
 bootstrap_summary(reference)
 start<-c(log(.01),inverse_bounded_transform(2,.5,5.5),log(.1));limited<-stats::optim(start,scalar,gr=gradient,method="L-BFGS-B",lower=lower,upper=upper,control=list(maxit=1))
 status<-if(limited$convergence==1) "iteration_limit" else "failed"
 failed<-make_fit_result(c("catchability","midpoint","mortality"),physical(limited$par),limited$par,objective(limited$par),limited$value,gradient(limited$par),"stats::optim/L-BFGS-B",status,paste0("code=",limited$convergence),-1,unname(limited$counts[["function"]]),1e-4)
 stopifnot(!failed$converged,diff(range(vapply(reports,function(r) r$objective$total,numeric(1))))<1e-7)
 print(list(limited_run=failed$backend_status,converged=failed$converged));print(reports[[1]]$objective);invisible(reports)
}
run_optimizer_example()
