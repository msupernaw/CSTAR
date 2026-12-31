# Gaussian log-recruitment deviations; specs/stochastic_recruitment.md.
.sr_vector <- function(values) {
 .obs_check(is.numeric(values)&&!is.complex(values)&&is.null(dim(values))&&length(values)>0&&all(is.finite(values)))
 as.double(values)
}
.sr_parameters <- function(sigma,rho,initialization,initial) {
 v<-.obs_finite(sigma,rho,initial);sigma<-v[1];rho<-v[2];initial<-v[3]
 .obs_check(sigma>=0&&abs(rho)<1)
 .obs_check(is.character(initialization)&&length(initialization)==1L&&!is.na(initialization)&&initialization %in% c("stationary","conditional"))
 .obs_check(initialization!="stationary"||initial==0)
 first_sd<-if(initialization=="stationary") sigma/sqrt((1-rho)*(1+rho)) else sigma
 .obs_check(is.finite(first_sd)&&is.finite(first_sd*first_sd)&&is.finite(sigma*sigma))
 list(sigma=sigma,rho=rho,initialization=initialization,initial=initial,first_sd=first_sd)
}
.sr_build <- function(values,sigma,rho,initialization,initial,generated) {
 values<-.sr_vector(values);p<-.sr_parameters(sigma,rho,initialization,initial);sigma<-p$sigma;rho<-p$rho;initial<-p$initial
 deviations<-conditional<-sds<-means<-variances<-innovations<-numeric(length(values))
 previous<-mu<-initial;variance<-0
 for(i in seq_along(values)) {
  cm<-if(i==1L&&initialization=="stationary") 0 else rho*previous
  sd<-if(i==1L) p$first_sd else sigma
  mu<-if(initialization=="stationary") 0 else rho*mu
  variance<-if(initialization=="stationary") p$first_sd*p$first_sd else (rho*rho)*variance+sigma*sigma
  .obs_check(is.finite(variance));value<-if(generated) .obs_finite(cm+sd*values[i])[1L] else values[i]
  z<-if(generated) values[i] else normal_residual(value,cm,sd)
  deviations[i]<-value;conditional[i]<-cm;sds[i]<-sd;means[i]<-mu;variances[i]<-variance;innovations[i]<-z;previous<-value
 }
 list(sigma=sigma,rho=rho,initialization=initialization,initial=initial,deviations=deviations,conditional_means=conditional,innovation_sds=sds,marginal_means=means,marginal_variances=variances,standardized_innovations=innovations)
}
recruitment_deviation_path <- function(innovations,sigma,rho=0,initialization="stationary",initial=0) .sr_build(innovations,sigma,rho,initialization,initial,TRUE)
recruitment_deviation_diagnostics <- function(deviations,sigma,rho=0,initialization="stationary",initial=0) {
 sigma<-.obs_finite(sigma)[1L];.obs_check(sigma>0);path<-.sr_build(deviations,sigma,rho,initialization,initial,FALSE)
 terms<-vapply(seq_along(path$deviations),function(i) normal_nll(path$deviations[i],path$conditional_means[i],path$innovation_sds[i]),numeric(1))
 list(path=path,nll_by_year=terms,total_nll=assemble_objective(paste0("deviation_",seq_along(terms)),terms)$total)
}
recruitment_deviation_nll <- function(deviations,sigma,rho=0,initialization="stationary",initial=0) recruitment_deviation_diagnostics(deviations,sigma,rho,initialization,initial)$total_nll
apply_recruitment_deviations <- function(baseline,deviations,marginal_means,marginal_variances,parameterization="mean") {
 baseline<-.pop_vector(baseline);deviations<-.sr_vector(deviations);means<-.sr_vector(marginal_means);variances<-.pop_vector(marginal_variances)
 .obs_check(length(baseline)==length(deviations)&&length(baseline)==length(means)&&length(baseline)==length(variances))
 .obs_check(is.character(parameterization)&&length(parameterization)==1L&&!is.na(parameterization)&&parameterization %in% c("mean","median"))
 vapply(seq_along(baseline),function(i) {
  b<-baseline[i];e<-deviations[i];m<-means[i];v<-variances[i]
  if(b==0||(e==m&&(parameterization=="median"||v==0))) return(b)
  terms<-c(log(b),e,-m,if(parameterization=="mean") -v/2 else 0);scale<-max(abs(terms));logvalue<-if(scale==0) 0 else scale*.obs_sum(terms/scale)
  .obs_check(!is.na(logvalue));.pop_exp(logvalue)
 },numeric(1))
}
stochastic_recruitment <- function(baseline,innovations,sigma,rho=0,initialization="stationary",initial=0,parameterization="mean") {
 baseline<-.pop_vector(baseline);path<-recruitment_deviation_path(innovations,sigma,rho,initialization,initial)
 values<-apply_recruitment_deviations(baseline,path$deviations,path$marginal_means,path$marginal_variances,parameterization)
 list(baseline=baseline,parameterization=parameterization,path=path,recruitment=values)
}
