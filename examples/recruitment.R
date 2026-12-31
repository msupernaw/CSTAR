# Rscript examples/recruitment.R; use library(cstar) for an installed package.
source("packages/R/R/recruitment.R")
r0 <- 100; phi0 <- 5; h <- .75; s0 <- r0*phi0
depletion <- c(0,.1,.2,.5,1,2)
print(data.frame(depletion=depletion,
  beverton_holt=vapply(depletion,function(d) beverton_holt_steepness(r0,phi0,h,d*s0),numeric(1)),
  ricker=vapply(depletion,function(d) ricker_steepness(r0,phi0,h,d*s0),numeric(1))))
stopifnot(abs(beverton_holt_steepness(r0,phi0,h,.2*s0)-h*r0) < 1e-10,
          abs(ricker_steepness(r0,phi0,h,.2*s0)-h*r0) < 1e-10,
          abs(ricker_equilibrium(r0,phi0,3,s0)-r0) < 1e-10)
