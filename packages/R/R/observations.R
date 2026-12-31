# Native survey observations, full likelihoods and residuals; specs/observations.md.
.obs_half <- 0.9189385332046727417803297364056176
.obs_max_sample <- 9007199254740991
.obs_check <- function(x) if (!isTRUE(x)) stop("Input outside the observation model domain")
.obs_finite <- function(...) {
  values <- list(...)
  .obs_check(all(vapply(values,function(x) is.numeric(x) && !is.complex(x) && length(x)==1L && is.finite(x),logical(1))))
  vapply(values,as.double,numeric(1),USE.NAMES=FALSE)
}
.obs_sum <- function(values) {
  total <- correction <- 0
  for (x in values) {
    updated <- total+x
    correction <- correction+if (abs(total)>=abs(x)) (total-updated)+x else (x-updated)+total
    total <- updated
  }
  total+correction
}
.obs_logtotal <- function(terms) {
  terms <- terms[terms != -Inf]
  if (length(terms)==0L) return(-Inf)
  peak <- max(terms)
  peak+log(.obs_sum(exp(terms-peak)))
}
survey_index <- function(numbers,total,selectivity,weights,survey_time,catchability=1,index_type="numbers") {
  .obs_check(is.character(index_type) && length(index_type)==1L && !is.na(index_type) && index_type %in% c("numbers","biomass"))
  numbers <- .pop_vector(numbers);total <- .pop_vector(total);selectivity <- .pop_vector(selectivity);weights <- .pop_vector(weights)
  .obs_check(length(numbers)==length(total) && length(numbers)==length(selectivity) && length(numbers)==length(weights))
  v <- .pop_scalar(survey_time,catchability);time <- v[1L];q <- v[2L];.obs_check(time<=1)
  logs <- index_logs <- rep(-Inf,length(numbers))
  for (a in seq_along(numbers)) {
    if (numbers[a]>0 && selectivity[a]>0) logs[a] <- log(numbers[a])+log(selectivity[a])-total[a]*time
    if (q>0 && (index_type=="numbers" || weights[a]>0)) index_logs[a] <- logs[a]+log(q)+if (index_type=="biomass") log(weights[a]) else 0
  }
  list(survey_time=time,catchability=q,index_type=index_type,
       numbers_at_survey=vapply(seq_along(numbers),function(a) survivors_at_time(numbers[a],total[a],time),numeric(1)),
       vulnerable_numbers_at_age=vapply(logs,.pop_exp,numeric(1)),index_at_age=vapply(index_logs,.pop_exp,numeric(1)),
       expected_index=.pop_exp(.obs_logtotal(index_logs)))
}
age_composition <- function(values) {
  values <- .pop_vector(values);peak <- max(values);.obs_check(peak>0)
  scaled <- values/peak
  scaled/.obs_sum(scaled)
}
normal_residual <- function(observed,expected,sd) {
  v <- .obs_finite(observed,expected,sd);observed <- v[1L];expected <- v[2L];sd <- v[3L];.obs_check(sd>0)
  difference <- observed-expected
  if (is.finite(difference)) difference/sd else observed/sd-expected/sd
}
normal_nll <- function(observed,expected,sd) {
  z <- normal_residual(observed,expected,sd)
  log(sd)+.obs_half+0.5*z*z
}
lognormal_residual <- function(observed,expected,sdlog,parameterization="mean") {
  .obs_check(is.character(parameterization) && length(parameterization)==1L && !is.na(parameterization) && parameterization %in% c("mean","median"))
  v <- .obs_finite(observed,expected,sdlog);observed <- v[1L];expected <- v[2L];sdlog <- v[3L]
  .obs_check(observed>0 && expected>0 && sdlog>0)
  (log(observed)-log(expected))/sdlog+if (parameterization=="mean") sdlog/2 else 0
}
lognormal_nll <- function(observed,expected,sdlog,parameterization="mean") {
  z <- lognormal_residual(observed,expected,sdlog,parameterization)
  log(observed)+log(sdlog)+.obs_half+0.5*z*z
}
.obs_counts <- function(values) {
  values <- .pop_vector(values);sample <- 0
  for (x in values) {
    .obs_check(x==floor(x) && x<=.obs_max_sample && x<=.obs_max_sample-sample)
    sample <- sample+x
  }
  list(values=values,n=sample)
}
.obs_probabilities <- function(values) {
  values <- .pop_vector(values);.obs_check(all(values<=1))
  delta <- .obs_sum(c(values,-1));.obs_check(abs(delta)<=1e-12)
  list(raw=values,delta=delta,normalized=values/(1+delta))
}
.obs_bd0 <- function(x,mean) {
  if (x==0) return(mean)
  if (abs(x-mean)<0.1*(x+mean)) {
    v <- (x-mean)/(x+mean);square <- v*v;result <- (x-mean)*v;term <- 2*x*v
    for (j in 1:1000) {
      term <- term*square;updated <- result+term/(2*j+1)
      if (updated==result) return(result)
      result <- updated
    }
    return(result)
  }
  x*(log(x)-log(mean))+mean-x
}
.obs_stirling <- function(x) {
  if (x<=15) return(lgamma(x+1)-((x+0.5)*log(x)-x+.obs_half))
  inverse <- 1/x;square <- inverse*inverse
  inverse*(1/12-square*(1/360-square*(1/1260-square*(1/1680-square*(1/1188-square*691/360360)))))
}
multinomial_nll <- function(counts,probabilities) {
  c <- .obs_counts(counts);p <- .obs_probabilities(probabilities)
  .obs_check(length(c$values)==length(p$raw))
  if (c$n==0) return(0)
  if (any(c$values>0 & p$raw==0)) return(Inf)
  positive <- which(c$values>0)
  if (length(positive)==1L) return(max(0,-c$n*(log(p$raw[positive])-log1p(p$delta))))
  cells <- which(p$raw>0)
  deviance <- .obs_sum(vapply(cells,function(i) .obs_bd0(c$values[i],c$n*p$raw[i]),numeric(1)))
  d <- p$delta;correction <- c$n*(-d*d/2+d*d*d/3-d*d*d*d/4)
  logs <- .obs_sum(log(c$values[positive]));errors <- .obs_sum(vapply(c$values[positive],.obs_stirling,numeric(1)))-.obs_stirling(c$n)
  max(0,.obs_sum(c(deviance,correction,(length(positive)-1)*.obs_half,0.5*(logs-log(c$n)),errors)))
}
.obs_scaled_residual <- function(difference,variance) {
  if (variance==0) return(if (difference==0) 0 else sign(difference)*Inf)
  difference/sqrt(variance)
}
multinomial_residuals <- function(counts,probabilities) {
  c <- .obs_counts(counts);p <- .obs_probabilities(probabilities)
  .obs_check(length(c$values)==length(p$raw) && c$n>0)
  expected <- c$n*p$normalized;differences <- c$values-expected
  list(sample_size=c$n,probabilities=p$normalized,observed_proportions=c$values/c$n,expected_counts=expected,raw_residuals=differences,
       pearson_residuals=vapply(seq_along(expected),function(i) .obs_scaled_residual(differences[i],expected[i]),numeric(1)),
       standardized_residuals=vapply(seq_along(expected),function(i) .obs_scaled_residual(differences[i],expected[i]*(1-p$normalized[i])),numeric(1)))
}
