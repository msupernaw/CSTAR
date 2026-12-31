# Scalar parameter transforms and named objectives; specs/estimation.md.
.est_bounds <- function(lower,upper) {v<-.obs_finite(lower,upper);.obs_check(v[1]<v[2]);v}
.est_logdistance <- function(upper,lower) {d<-upper-lower;if(is.finite(d)) log(d) else log(upper/2-lower/2)+log(2)}
positive_transform <- function(unconstrained) {
  u<-.obs_finite(unconstrained);value<-exp(u);.obs_check(is.finite(value)&&value>0);value
}
inverse_positive_transform <- function(value) {value<-.obs_finite(value);.obs_check(value>0);log(value)}
bounded_transform <- function(unconstrained,lower,upper) {
  u<-.obs_finite(unconstrained);b<-.est_bounds(lower,upper);lower<-b[1];upper<-b[2]
  tail<-exp(-abs(u));tail<-tail/(1+tail);width<-upper-lower
  value<-if(is.finite(width)) {if(u>=0) upper-width*tail else lower+width*tail} else {if(u>=0) lower*tail+upper*(1-tail) else lower*(1-tail)+upper*tail}
  .obs_check(is.finite(value)&&lower<value&&value<upper);value
}
inverse_bounded_transform <- function(value,lower,upper) {
  value<-.obs_finite(value);b<-.est_bounds(lower,upper);lower<-b[1];upper<-b[2];.obs_check(lower<value&&value<upper)
  .est_logdistance(value,lower)-.est_logdistance(upper,value)
}
positive_log_jacobian <- function(unconstrained) .obs_finite(unconstrained)[1L]
bounded_log_jacobian <- function(unconstrained,lower,upper) {
  u<-.obs_finite(unconstrained);b<-.est_bounds(lower,upper)
  (.est_logdistance(b[2],b[1])-abs(u))-2*log1p(exp(-abs(u)))
}
assemble_objective <- function(names,contributions,weights=NULL) {
  .obs_check(is.character(names)&&is.null(dim(names))&&length(names)>0&&!anyNA(names)&&all(nchar(names)>0)&&!anyDuplicated(names))
  .obs_check(is.numeric(contributions)&&!is.complex(contributions)&&is.null(dim(contributions))&&length(contributions)==length(names)&&!anyNA(contributions)&&all(contributions!=-Inf))
  contributions<-as.double(contributions);weights<-if(is.null(weights)) rep(1,length(names)) else .pop_vector(weights)
  .obs_check(length(weights)==length(names));weighted<-numeric(length(names))
  for(i in seq_along(names)) {
    weighted[i]<-if(weights[i]==0) 0 else contributions[i]*weights[i]
    .obs_check(is.infinite(contributions[i])||is.finite(weighted[i]))
  }
  if(any(weighted==Inf)) total<-Inf else {
    scale<-max(abs(weighted));total<-if(scale==0) 0 else scale*.obs_sum(weighted/scale)
    .obs_check(!is.na(total)&&total!=-Inf)
  }
  list(names=as.character(names),contributions=contributions,weights=weights,weighted_contributions=weighted,total=total)
}
