source("packages/R/R/observations.R")
obs_vec <- function(x) if (x %in% c("","~")) numeric() else as.numeric(strsplit(x,"|",fixed=TRUE)[[1]])
obs_rows <- function(x) read.csv(file.path("tests/fixtures",x),colClasses="character",na.strings="")
obs_close <- function(a,b,atol=1e-10) {
 stopifnot(length(a)==length(b),!any(is.na(a)))
 inf <- is.infinite(b);stopifnot(all(a[inf]==b[inf]),all(is.finite(a[!inf])),all(abs(a[!inf]-b[!inf])<=atol+1e-12*abs(b[!inf])))
}
obs_error <- function(fn) stopifnot(inherits(try(fn(),silent=TRUE),"try-error"))
for (r in seq_len(nrow(obs_rows("observations_scalar.csv")))) {
 x <- obs_rows("observations_scalar.csv")[r,];args <- unname(lapply(x[c("observed","expected","spread")],as.numeric))
 if(x$parameterization!="~") args <- c(args,list(x$parameterization))
 fn <- function() do.call(x$routine,args)
 if(x$expected_value=="error") obs_error(fn) else obs_close(fn(),as.numeric(x$expected_value))
}
results <- list()
x <- obs_rows("survey_cases.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];results[[r$case]]<-survey_index(obs_vec(r$numbers),obs_vec(r$total),obs_vec(r$selectivity),obs_vec(r$weights),as.numeric(r$survey_time),as.numeric(r$catchability),r$index_type)}
x <- obs_rows("survey_expected.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];a<-results[[r$case]][[r$field]];if(r$field=="index_type") stopifnot(a==r$expected) else obs_close(a,obs_vec(r$expected),1e-323)}
x <- obs_rows("age_composition_cases.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];if(r$expected=="error") obs_error(function() age_composition(obs_vec(r$values))) else obs_close(age_composition(obs_vec(r$values)),obs_vec(r$expected),1e-323)}
results<-list();x<-obs_rows("multinomial_cases.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];counts<-obs_vec(r$counts);p<-obs_vec(r$probabilities)
 if(r$expected_nll=="error") obs_error(function() multinomial_nll(counts,p)) else {e<-as.numeric(r$expected_nll);obs_close(multinomial_nll(counts,p),e,if(is.finite(e)&&e>0&&e<1e-100) 1e-323 else 1e-10)}
 if(r$diagnostics=="yes") results[[r$case]]<-multinomial_residuals(counts,p) else if(r$diagnostics=="error"||sum(counts)==0) obs_error(function() multinomial_residuals(counts,p))
}
x<-obs_rows("multinomial_expected.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];obs_close(results[[r$case]][[r$field]],obs_vec(r$expected))}
obs_close(normal_nll(2,3,.5),-dnorm(2,3,.5,log=TRUE))
obs_close(lognormal_nll(2,3,.5),-dlnorm(2,log(3)-.5^2/2,.5,log=TRUE))
obs_close(multinomial_nll(c(2,3,5),c(.2,.3,.5)),-dmultinom(c(2,3,5),prob=c(.2,.3,.5),log=TRUE))
for(fn in list(function() survey_index(1,0,1,1,2),function() survey_index(1,0,-1,1,0),function() survey_index(1,c(0,0),1,1,0),function() survey_index(1e308,0,1e308,1,0,0))) obs_error(fn)
cat("Observation references and native density checks passed\n")
