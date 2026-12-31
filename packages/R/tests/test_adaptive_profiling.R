adaptive_refit<-function(mode,x) {
 if(mode=='plateau') return(list(nll=if(abs(x)<=1) abs(x) else if(abs(x)<=2) 1 else abs(x)-1,accepted=TRUE))
 if(mode=='better_lower'&&x== -1||mode=='better_upper'&&x==1) return(list(nll=-1,accepted=TRUE))
 if(mode=='infinite_lower'&&x== -1) return(list(nll=Inf,accepted=TRUE))
 if(mode=='roundoff_lower'&&x== -1) return(list(nll=-5e-9,accepted=TRUE))
 accepted<-!(mode=='reject_lower'&&x== -1||mode=='reject_upper'&&x==1||mode=='reject_later_upper'&&x==.75)
 list(nll=x*x-if(mode=='negative_offset') 100 else 0,accepted=accepted)
}
results<-traces<-list();cases<-obs_rows('adaptive_profiling_cases.csv')
for(i in seq_len(nrow(cases))) {
 row<-cases[i,];p<-likelihood_profile(obs_vec(row$grid),obs_vec(row$nll),prof_flags(row$accepted),as.numeric(row$reference_parameter),as.numeric(row$reference_nll),as.numeric(row$nll_tolerance))
 trace<-numeric();refit<-function(x) {trace<<-c(trace,x);adaptive_refit(row$callback,x)}
 args<-list(p,refit,as.numeric(row$cutoff),as.numeric(row$parameter_tolerance),as.numeric(row$max_evaluations))
 if(row$expected_status=='error') {obs_error(function() do.call(refine_profile_interval,args));stopifnot(length(trace)==0)} else {
  value<-do.call(refine_profile_interval,args);results[[row$case]]<-value;traces[[row$case]]<-trace
  stopifnot(value$status==row$expected_status,value$evaluations==length(trace),!anyDuplicated(trace))
 }
}
expected<-obs_rows('adaptive_profiling_expected.csv')
for(i in seq_len(nrow(expected))) {
 row<-expected[i,];result<-results[[row$case]];field<-row$field
 value<-if(field=='callback_parameters') traces[[row$case]] else if(startsWith(field,'profile.')) result$profile[[substring(field,9)]] else result[[field]]
 text<-row$expected
 if(text=='~') stopifnot(is.null(value)||length(value)==0) else if(field %in% c('status','lower_status','upper_status','profile.status')) stopifnot(value==text) else {
  e<-strsplit(text,'|',fixed=TRUE)[[1]]
  if(all(e %in% c('true','false'))) stopifnot(identical(as.logical(value),e=='true')) else stopifnot(identical(as.double(value),obs_vec(text)))
 }
}
p<-likelihood_profile(c(-2,0,2),c(4,0,4),rep(TRUE,3),0,0);refit<-function(x) list(nll=x*x,accepted=TRUE)
value<-refine_profile_interval(p,refit,.5,1e-9,100);stopifnot(value$complete,value$evaluations<=100)
for(side in c('lower','upper')) {
 root<-if(side=='lower') -sqrt(.5) else sqrt(.5);b<-value[[paste0(side,'_bracket')]]
 stopifnot(b[1]<=root,root<=b[2],b[2]-b[1]<=1e-9,abs(value[[side]]-root)<=.5e-9)
}
value$profile$grid[1]<--999;stopifnot(identical(p$grid,c(-2,0,2)))
p$status<-'fake';p$delta_nll[]<-999;stopifnot(refine_profile_interval(p,refit,.5,.125,100)$complete)
for(bad in list(list(),list(nll=0),list(nll=TRUE,accepted=TRUE),list(nll=c(0,0),accepted=TRUE),list(nll=0,accepted=1),list(nll=NaN,accepted=FALSE),list(nll=-Inf,accepted=FALSE))) obs_error(function() refine_profile_interval(p,function(x) bad))
obs_error(function() refine_profile_interval(p,NULL));obs_error(function() refine_profile_interval(p,refit,.5,TRUE));obs_error(function() refine_profile_interval(p,refit,.5,.1,TRUE))
throwing<-function(x) stop('callback failed');stopifnot(grepl('callback failed',as.character(try(refine_profile_interval(p,throwing),silent=TRUE)),fixed=TRUE))
q<-likelihood_profile(c(1,1+.Machine$double.eps),c(0,4),c(TRUE,TRUE),1,0)
precision<-refine_profile_interval(q,throwing,.5,1e-20,100);stopifnot(precision$upper_status=='precision_limit',precision$evaluations==0)
huge<-likelihood_profile(c(-1.7e308,-1e308,1e308),c(.49,0,4),rep(TRUE,3),-1e308,0)
value<-refine_profile_interval(huge,function(x) list(nll=(x/1e308+1)^2,accepted=TRUE),.5,1.1e308,2)
stopifnot(value$upper==huge$reference_parameter/2,value$evaluations==1)
cat('Adaptive profile references, accuracy, callbacks and limits passed\n')
