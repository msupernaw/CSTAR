source("packages/R/R/overdispersion.R")
results <- list();x <- obs_rows("dirichlet_multinomial_cases.csv")
for(i in seq_len(nrow(x))) {
 r <- x[i,];counts <- obs_vec(r$counts);p <- obs_vec(r$probabilities);theta <- as.numeric(r$concentration)
 if(r$expected_nll=="error") obs_error(function() dirichlet_multinomial_nll(counts,p,theta)) else {
  e <- as.numeric(r$expected_nll);obs_close(dirichlet_multinomial_nll(counts,p,theta),e,if(is.finite(e)&&e>0&&e<1e-100) 1e-323 else 1e-7)
 }
 if(r$diagnostics=="yes") results[[r$case]] <- dirichlet_multinomial_residuals(counts,p,theta) else obs_error(function() dirichlet_multinomial_residuals(counts,p,theta))
}
x <- obs_rows("dirichlet_multinomial_expected.csv")
for(i in seq_len(nrow(x))) {r<-x[i,];obs_close(results[[r$case]][[r$field]],obs_vec(r$expected))}
x <- obs_rows("dirichlet_multinomial_ess.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];fn<-function() dirichlet_multinomial_effective_sample_size(as.numeric(r$sample_size),as.numeric(r$concentration))
 if(r$expected=="error") obs_error(fn) else obs_close(fn(),as.numeric(r$expected))
}
for(theta in c(.001,.1,1,10,1e4,1e12,1e308)) {
 counts<-c(2,3,5);p<-c(.2,.3,.5)
 obs_close(dirichlet_multinomial_nll(counts,p,theta),dirichlet_multinomial_nll(rev(counts),rev(p),theta))
 d<-dirichlet_multinomial_residuals(counts,p,theta);stopifnot(d$effective_sample_size>=1,d$effective_sample_size<=10)
 obs_close(d$count_variances,10*p*(1-p)*d$variance_inflation)
}
obs_close(dirichlet_multinomial_nll(counts,p,1e12),multinomial_nll(counts,p),1e-9)
for(theta in c(.1,2,20)) {
 probability<-0
 for(a in 0:5) for(b in 0:(5-a)) probability<-probability+exp(-dirichlet_multinomial_nll(c(a,b,5-a-b),p,theta))
 obs_close(probability,1)
 total<-sum(vapply(0:3,function(a) exp(-dirichlet_multinomial_nll(c(a,3-a,2),p,theta)),numeric(1)))
 obs_close(total,exp(-dirichlet_multinomial_nll(c(3,2),c(.5,.5),theta)))
}
for(bad in list(TRUE,numeric(),1i,"1")) {
 obs_error(function() dirichlet_multinomial_nll(1,1,bad))
 obs_error(function() dirichlet_multinomial_effective_sample_size(bad,1))
}
# Independent ordinary-case log-beta/gamma evaluation from base R.
alpha<-c(3,4,5);counts<-c(1,2,3);n<-sum(counts)
reference<- -lgamma(n+1)+sum(lgamma(counts+1))+lgamma(sum(alpha)+n)-lgamma(sum(alpha))+sum(lgamma(alpha)-lgamma(alpha+counts))
obs_close(dirichlet_multinomial_nll(counts,alpha/sum(alpha),sum(alpha)),reference)
cat("Dirichlet-multinomial references, normalization, aggregation and limit checks passed\n")
