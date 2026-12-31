# Rscript examples/profile_coverage.R from the repository root. No external packages.
for(file in c('population','observations','estimation','fit_diagnostics','profiling')) source(file.path('packages/R/R',paste0(file,'.R')))
run_profile_coverage <- function(verbose=TRUE) {
 rows<-function(file) read.csv(file.path('tests/fixtures',file),colClasses='character')
 references<-rows('profile_coverage_intervals_expected.csv');frequencies<-rows('profile_coverage_counts.csv');expected<-rows('profile_coverage_expected.csv')
 cache<-new.env(parent=emptyenv());summaries<-list();callback_evaluations<-0
 scenarios<-rows('profile_coverage_scenarios.csv')
 for(i in seq_len(nrow(scenarios))) {
  scenario<-scenarios[i,];name<-scenario$scenario;n<-as.numeric(scenario$sample_size);p<-as.numeric(scenario$true_probability);replicates<-as.numeric(scenario$replicates)
  cutoff<-as.numeric(scenario$cutoff);tolerance<-as.numeric(scenario$parameter_tolerance);covered<-0;masses<-inside_masses<-numeric();total<-0
  for(k in 0:n) {
   objective<-function(value) multinomial_nll(c(k,n-k),c(value,1-value))
   baseline<-objective(k/n);key<-paste(n,k,cutoff,tolerance,sep='|')
   if(!exists(key,envir=cache,inherits=FALSE)) {
    epsilon<-2^-30;grid<-sort(unique(c(0,epsilon,k/n,1-epsilon,1)))
    profile<-likelihood_profile(grid,vapply(grid,objective,numeric(1)),rep(TRUE,length(grid)),k/n,baseline)
    refined<-refine_profile_interval(profile,function(x) list(nll=objective(x),accepted=TRUE),cutoff,tolerance,100)
    stopifnot(refined$profile$usable,refined$sampled_components==1,refined$evaluations<=100)
    endpoints<-numeric(2)
    for(side in c('lower','upper')) {
     boundary<-if(side=='lower') 0 else 1;endpoint<-refined[[side]]
     if(is.null(endpoint)) {
      stopifnot(refined[[paste0(side,'_status')]]=='grid_limit',is.finite(objective(boundary)),objective(boundary)-baseline<=cutoff)
      endpoint<-boundary
     } else {b<-refined[[paste0(side,'_bracket')]];stopifnot(b[2]-b[1]<=tolerance)}
     endpoints[if(side=='lower') 1 else 2]<-endpoint
    }
    cache[[key]]<-endpoints;callback_evaluations<-callback_evaluations+refined$evaluations
   }
   endpoints<-cache[[key]];lower<-endpoints[1];upper<-endpoints[2]
   reference<-references[references$scenario==name & as.numeric(references$count)==k,];stopifnot(nrow(reference)==1)
   stopifnot(abs(lower-as.numeric(reference$lower))<=tolerance/2+1e-12,abs(upper-as.numeric(reference$upper))<=tolerance/2+1e-12)
   cost<-objective(p);delta<-cost-baseline;inside<-lower<=p&&p<=upper
   stopifnot(inside==(delta<=cutoff),inside==(reference$covers_true=='true'),abs(delta-as.numeric(reference$delta_at_true))<1e-9,abs(-cost-as.numeric(reference$log_probability_mass))<1e-9)
   mass<-exp(-cost);masses<-c(masses,mass);if(inside) inside_masses<-c(inside_masses,mass)
   f<-frequencies[frequencies$scenario==name & as.numeric(frequencies$count)==k,];stopifnot(nrow(f)==1)
   frequency<-as.numeric(f$frequency);stopifnot(frequency>=0,frequency==floor(frequency));covered<-covered+frequency*inside;total<-total+frequency
  }
  stopifnot(total==replicates)
  exact<-sum(inside_masses);observed<-covered/replicates
  values<-c(covered_replicates=covered,observed_coverage=observed,exact_coverage=exact,mc_standard_error=sqrt(exact*(1-exact)/replicates),nominal_coverage=.95,probability_mass_sum=sum(masses))
  stopifnot(abs(values[['probability_mass_sum']]-1)<1e-12)
  for(field in names(values)) {e<-expected[expected$scenario==name & expected$field==field,];stopifnot(nrow(e)==1,abs(values[[field]]-as.numeric(e$expected))<1e-11)}
  summaries[[name]]<-values
  if(verbose) cat(sprintf('%s: observed=%.6f, exact=%.9f, MC_SE=%.6f, nominal=0.95\n',name,observed,exact,values[['mc_standard_error']]))
 }
 stopifnot(length(ls(cache))==122)
 if(verbose) cat('distinct intervals',length(ls(cache)),'callback evaluations',callback_evaluations,'\n')
 invisible(list(summaries=summaries,distinct_intervals=length(ls(cache)),callback_evaluations=callback_evaluations))
}
run_profile_coverage()
