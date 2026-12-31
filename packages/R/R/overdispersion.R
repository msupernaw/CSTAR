# Native Dirichlet–multinomial observations; specs/overdispersion.md.
.dm_concentration <- function(x) {v <- .obs_finite(x);.obs_check(v>0);v}
.dm_inflation <- function(n,theta) 1+(n-1)/(1+theta)
dirichlet_multinomial_effective_sample_size <- function(sample_size,concentration) {
  counts <- .obs_counts(sample_size);n <- counts$n;theta <- .dm_concentration(concentration)
  .obs_check(length(counts$values)==1L)
  if(n==0) 0 else n/.dm_inflation(n,theta)
}
.dm_softplus <- function(x) pmax(x,0)+log1p(exp(-abs(x)))
.dm_rising_correction <- function(logalpha,count) {
  if(count<=1) return(0)
  .obs_sum(.dm_softplus(log(seq_len(as.integer(count)-1L))-logalpha))
}
.dm_factorial_ratio <- function(logalpha,count) {
  if(count==0) return(0)
  if(count==1) return(logalpha)
  alpha <- exp(logalpha);j <- seq_len(as.integer(count)-1L)
  .obs_sum(c(logalpha,log1p((alpha-1)/(j+1))))
}
dirichlet_multinomial_nll <- function(counts,probabilities,concentration) {
  counts <- .obs_counts(counts);p <- .obs_probabilities(probabilities);theta <- .dm_concentration(concentration);n <- counts$n
  .obs_check(length(counts$values)==length(p$raw) && n<=1000000)
  if(n==0) return(0)
  if(any(counts$values>0 & p$raw==0)) return(Inf)
  if(sum(p$raw>0)==1) return(0)
  occupied <- which(counts$values>0)
  if(length(occupied)==1L) {
    i <- occupied[1L];missing <- .obs_sum(p$raw[-i])/(1+p$delta);alpha <- theta*p$normalized[i]
    tail <- if(n==1) numeric() else log1p((theta*missing)/(alpha+seq_len(as.integer(n)-1L)))
    return(max(0,.obs_sum(c(-log(p$raw[i])+log1p(p$delta),tail))))
  }
  lt <- log(theta);ld <- log1p(p$delta)
  if(theta>=n) {
    terms <- vapply(occupied,function(i) -.dm_rising_correction(lt+log(p$raw[i])-ld,counts$values[i]),numeric(1))
    value <- .obs_sum(c(multinomial_nll(counts$values,p$raw),.dm_rising_correction(lt,n),terms))
  } else {
    terms <- vapply(occupied,function(i) -.dm_factorial_ratio(lt+log(p$raw[i])-ld,counts$values[i]),numeric(1))
    value <- .obs_sum(c(.dm_factorial_ratio(lt,n),terms))
  }
  max(0,value)
}
dirichlet_multinomial_residuals <- function(counts,probabilities,concentration) {
  counts <- .obs_counts(counts);p <- .obs_probabilities(probabilities);theta <- .dm_concentration(concentration);n <- counts$n
  .obs_check(length(counts$values)==length(p$raw) && n>0)
  inflation <- .dm_inflation(n,theta);expected <- n*p$normalized;differences <- counts$values-expected
  variances <- (expected*(1-p$normalized))*inflation
  list(sample_size=n,concentration=theta,variance_inflation=inflation,effective_sample_size=n/inflation,
       probabilities=p$normalized,observed_proportions=counts$values/n,expected_counts=expected,
       count_variances=variances,raw_residuals=differences,
       standardized_residuals=vapply(seq_along(differences),function(i) .obs_scaled_residual(differences[i],variances[i]),numeric(1)))
}
