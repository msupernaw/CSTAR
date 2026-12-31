# Run from the repository root; use library(cstar) for an installed package.
source("packages/R/R/growth.R")
source("packages/R/R/life_history.R")
ages <- 1:10
lengths <- vapply(ages, function(age) von_bertalanffy(100,.2,0,age), numeric(1))
# Scalar kernels are mapped explicitly rather than relying on implicit recycling.
print(data.frame(age=ages, length=lengths,
  weight=vapply(lengths, function(x) length_weight(x,.01,3), numeric(1)),
  mature_fraction=vapply(ages, function(x) maturity_logistic95(x,3,6), numeric(1)),
  surviving_fraction=vapply(ages, function(x) survival(.2,x), numeric(1))))
key <- age_length_key(lengths, rep(.1,10), c(0,20,40,60,80,Inf), "lognormal")
stopifnot(all(abs(rowSums(key)-1) < 1e-12))
