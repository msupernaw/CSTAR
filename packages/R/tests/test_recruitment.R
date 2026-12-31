source("packages/R/R/growth.R")
source("packages/R/R/life_history.R")
source("packages/R/R/recruitment.R")
close_sr <- function(actual, expected, atol = 1e-10) {
  stopifnot(is.finite(actual), actual >= 0, abs(actual - expected) <= atol + 1e-12 * abs(expected))
}
for (filename in c("recruitment.csv", "recruitment_invalid.csv")) {
  fixture <- read.csv(file.path("tests/fixtures", filename), colClasses="character", na.strings="")
  for (i in seq_len(nrow(fixture))) {
    row <- fixture[i, ]
    args <- as.list(as.numeric(unlist(row[paste0("arg",1:4)])))
    args <- args[!vapply(row[paste0("arg",1:4)], is.na, logical(1))]
    if (filename == "recruitment_invalid.csv") {
      stopifnot(inherits(try(do.call(row$routine,args),silent=TRUE),"try-error"))
    } else {
      actual <- do.call(row$routine,args)
      expected <- as.numeric(row$expected)
      if (!is.finite(actual) || actual < 0 || abs(actual-expected) > 1e-323+1e-12*abs(expected))
        stop(paste("Recruitment fixture failed:",row$routine,"row",i,"actual",actual,"expected",expected))
    }
  }
  cat(nrow(fixture), filename, "cases passed\n")
}
r0 <- 100; phi0 <- 5; s0 <- r0*phi0
for (h in c(.2,.3,.75,.99)) {
  close_sr(beverton_holt_steepness(r0,phi0,h,s0),r0)
  close_sr(beverton_holt_steepness(r0,phi0,h,.2*s0),h*r0)
}
for (h in c(.2,.3,.75,1,2)) {
  a <- log(5*h)/.8
  close_sr(ricker_steepness(r0,phi0,h,s0),r0)
  close_sr(ricker_steepness(r0,phi0,h,.2*s0),h*r0)
  for (s in c(0,1,50,100,500,1000)) {
    close_sr(ricker(exp(a)/phi0,a/s0,s),ricker_equilibrium(r0,phi0,a,s))
    close_sr(ricker_equilibrium(r0,phi0,a,s),ricker_steepness(r0,phi0,h,s))
  }
}
for (h in c(.3,.75,.99)) for (s in c(0,1,50,100,500,1000))
  close_sr(beverton_holt(4*h*r0/(5*h-1),s0*(1-h)/(5*h-1),s),beverton_holt_steepness(r0,phi0,h,s))
for (s in c(0,.1,1,10,100)) {
  close_sr(shepherd(2,50,1,s),beverton_holt(100,50,s))
  close_sr(deriso(2,.1,-1,s),beverton_holt(20,10,s))
  close_sr(deriso(2,.1,0,s),ricker(2,.1,s))
  for (shape in c(-1e-10,1e-10)) close_sr(deriso(2,.1,shape,s),ricker(2,.1,s),1e-7)
  close_sr(beverton_holt_dep(100,50,1,s),beverton_holt(100,50,s))
  close_sr(beverton_holt_steepness(100,5,.2,s),s/5)
  close_sr(ricker_steepness(100,5,.2,s),s/5)
  close_sr(beverton_holt(100,50,s),beverton_holt(100,500,s*10))
  close_sr(ricker(2,.1,s),ricker(.2,.01,s*10))
}
close_sr(beverton_holt_dep(100,100,2,10),50)
for (model in list(function(s) beverton_holt(100,50,s),function(s) beverton_holt_dep(100,100,2,s))) {
  values <- vapply(0:99,model,numeric(1))
  stopifnot(all(diff(values) >= 0),all(values >= 0 & values <= 100))
}
stopifnot(ricker(2,.1,10) > ricker(2,.1,20))
for (value in list(TRUE,numeric(),1+1i,"1"))
  stopifnot(inherits(try(constant_recruitment(value),silent=TRUE),"try-error"))
# Integer arguments are promoted before products, preventing R integer overflow.
close_sr(beverton_holt(100L,2000000000L,2000000000L),50)
spawning <- sum(vapply(1:10,function(age) 1000*length_weight(von_bertalanffy(100,.2,0,age),.01,3)*maturity_logistic95(age,3,6),numeric(1)))
close_sr(beverton_holt(1000,spawning,spawning),500)

# Construct the nearest representable h below one without decimal parsing.
h <- 1 - .Machine$double.eps / 2
close_sr(beverton_holt_steepness(100,5,h,500),100)
close_sr(beverton_holt_steepness(100,5,h,100),h*100)
