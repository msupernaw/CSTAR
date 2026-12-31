# Rscript examples/bootstrap_coverage.R from the repository root.
for(file in c('population','observations','estimation','fit_diagnostics','profiling','bootstrap')) source(file.path('packages/R/R',paste0(file,'.R')))
run_bootstrap_coverage <- function(verbose=TRUE) {
 rows<-function(file) read.csv(file.path('tests/fixtures',file),colClasses='character')
 covers<-function(p,b) b[1]-1e-12<=p&&p<=b[2]+1e-12
 fit<-function(n,k) {
  point<-k/n;cost<-multinomial_nll(c(k,n-k),c(point,1-point));g<-if(k==0) n else if(k==n) -n else -k/point+(n-k)/(1-point)
  list(estimate=point,accepted=is.finite(cost)&&box_gradient_diagnostics(point,g,0,1,1e-8)$stationary)
 }
 draws<-rows('bootstrap_binomial_draws.csv');refs<-rows('bootstrap_binomial_expected.csv');decisions<-rows('bootstrap_coverage_membership.csv');expected<-rows('bootstrap_coverage_expected.csv');outer<-rows('profile_coverage_counts.csv')
 cache<-new.env(parent=emptyenv());attempted<-failed<-0;meta<-rows('bootstrap_binomial_meta.csv')
 for(i in seq_len(nrow(meta))) {
  n<-as.numeric(meta$sample_size[i]);k<-as.numeric(meta$observed_count[i]);b<-as.numeric(meta$bootstrap_replicates[i]);level<-as.numeric(meta$confidence[i]);point<-fit(n,k);stopifnot(point$accepted);point<-point$estimate
  d<-draws[as.numeric(draws$sample_size)==n & as.numeric(draws$observed_count)==k,];estimates<-numeric();flags<-logical()
  for(j in seq_len(nrow(d))) {r<-fit(n,as.numeric(d$bootstrap_count[j]));f<-as.numeric(d$frequency[j]);stopifnot(f>0);estimates<-c(estimates,rep(r$estimate,f));flags<-c(flags,rep(r$accepted,f))}
  stopifnot(length(estimates)==b)
  masses<-vapply(0:n,function(j) exp(-multinomial_nll(c(j,n-j),c(point,1-point))),numeric(1));stopifnot(abs(sum(masses)-1)<1e-12,abs(sum((0:n)/n*masses)-point)<1e-12,abs(sum(masses*((0:n)/n-point)^2)-point*(1-point)/n)<1e-12)
  tail<-(1-level)/2;cdf<-cumsum(masses);qlo<-(which(cdf>=tail)[1]-1)/n;qhi<-(which(cdf>=1-tail)[1]-1)/n;reports<-list()
  for(method in c('percentile','basic')) {
   report<-bootstrap_interval(point,estimates,flags,level,method);stopifnot(report$status=='ok',report$successful==b,report$failed==0)
   ideal<-if(method=='percentile') c(qlo,qhi) else c(point+(point-qhi),point+(point-qlo))
   r<-refs[as.numeric(refs$sample_size)==n & as.numeric(refs$observed_count)==k & refs$method==method,];stopifnot(nrow(r)==1)
   for(field in c('bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper')) stopifnot(abs(report[[field]]-as.numeric(r[[field]]))<1e-11)
   stopifnot(all(abs(ideal-c(as.numeric(r$limiting_lower),as.numeric(r$limiting_upper)))<1e-11))
   reports[[method]]<-list(report=report,ideal=ideal)
  }
  cache[[paste(n,k,sep='|')]]<-reports;attempted<-attempted+b;failed<-failed+b-sum(flags)
 }
 summaries<-list();scenarios<-rows('profile_coverage_scenarios.csv')
 for(i in seq_len(nrow(scenarios))) {
  s<-scenarios[i,];name<-s$scenario;n<-as.numeric(s$sample_size);p<-as.numeric(s$true_probability);reps<-as.numeric(s$replicates);cutoff<-as.numeric(s$cutoff)
  for(method in c('percentile','basic')) {
   covered<-lr_count<-total<-0;mass_inside<-ideal_inside<-lr_mass<-weighted_bias<-numeric()
   for(k in 0:n) {
    item<-cache[[paste(n,k,sep='|')]][[method]];report<-item$report;inside<-covers(p,c(report$lower,report$upper));ideal_inside_flag<-covers(p,item$ideal)
    r<-decisions[decisions$scenario==name & as.numeric(decisions$count)==k & decisions$method==method,];stopifnot(nrow(r)==1,inside==(r$covers_finite=='true'),ideal_inside_flag==(r$covers_limiting=='true'))
    f<-outer[outer$scenario==name & as.numeric(outer$count)==k,];stopifnot(nrow(f)==1);frequency<-as.numeric(f$frequency)
    cost<-multinomial_nll(c(k,n-k),c(p,1-p));mass<-exp(-cost);baseline<-multinomial_nll(c(k,n-k),c(k/n,1-k/n));lr_inside<-cost-baseline<=cutoff
    covered<-covered+frequency*inside;lr_count<-lr_count+frequency*lr_inside;total<-total+frequency
    if(inside) mass_inside<-c(mass_inside,mass)
    if(ideal_inside_flag) ideal_inside<-c(ideal_inside,mass)
    if(lr_inside) lr_mass<-c(lr_mass,mass)
    weighted_bias<-c(weighted_bias,frequency*report$bias/reps)
   }
   stopifnot(total==reps);exact<-sum(mass_inside)
   values<-c(covered_replicates=covered,observed_coverage=covered/reps,conditional_coverage=exact,limiting_coverage=sum(ideal_inside),outer_mc_standard_error=sqrt(exact*(1-exact)/reps),mean_estimated_bias=sum(weighted_bias),lr_observed_coverage=lr_count/reps,lr_exact_coverage=sum(lr_mass),bootstrap_failed_fits=failed)
   for(field in names(values)) {r<-expected[expected$scenario==name & expected$method==method & expected$field==field,];stopifnot(nrow(r)==1,abs(values[[field]]-as.numeric(r$expected))<1e-11)}
   summaries[[paste(name,method,sep='|')]]<-values
   if(verbose) cat(sprintf('%s %s: observed=%.6f, fixed-B=%.9f, limiting=%.9f, LR=%.9f, outer_MC_SE=%.6f\n',name,method,values[['observed_coverage']],exact,values[['limiting_coverage']],values[['lr_exact_coverage']],values[['outer_mc_standard_error']]))
  }
 }
 original<-cache[['20|1']]$percentile$report;damaged<-original$replicate_estimates;flags<-original$accepted;damaged[1]<-NaN;flags[1]<-FALSE
 partial<-bootstrap_interval(original$estimate,damaged,flags);absent<-bootstrap_interval(original$estimate,rep(NaN,length(flags)),rep(FALSE,length(flags)))
 stopifnot(partial$status=='partial',partial$failed==1,partial$successful==length(flags)-1,absent$status=='insufficient_success',is.null(absent$lower),absent$successful==0,length(ls(cache))==122,attempted==122*1999,failed==0)
 if(verbose) cat('bootstrap attempts',attempted,'failed',failed,'injected failure status',partial$status,'\n')
 invisible(list(summaries=summaries,datasets=length(ls(cache)),attempted=attempted,failed=failed,failure_demo=partial,insufficient_demo=absent))
}
run_bootstrap_coverage()
