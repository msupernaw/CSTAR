source("packages/R/R/population.R")
source("packages/R/R/catch_inversion.R")
ci_vec <- function(text) if (text %in% c("","~")) numeric() else as.numeric(strsplit(gsub(";","|",text,fixed=TRUE),"|",fixed=TRUE)[[1L]])
ci_mat <- function(text) do.call(rbind,lapply(strsplit(text,";",fixed=TRUE)[[1L]],ci_vec))
ci_flat <- function(value) if (is.matrix(value)) as.double(t(value)) else as.double(value)
ci_close <- function(actual,expected,atol=1e-323) {
  actual <- ci_flat(actual);expected <- ci_flat(expected)
  stopifnot(length(actual) == length(expected),all(is.finite(actual)),all(actual >= 0),all(abs(actual-expected) <= atol+1e-12*abs(expected)))
}
ci_read <- function(name) read.csv(file.path("tests/fixtures",name),colClasses="character",na.strings="")
inputs <- ci_read("catch_forward_cases.csv");results <- list()
for (i in seq_len(nrow(inputs))) {
  row <- inputs[i,];n <- ci_vec(row$numbers);m <- ci_vec(row$natural);s <- ci_mat(row$selectivity);shares <- ci_vec(row$shares);w <- ci_vec(row$weights)
  value <- catch_at_fishing_level(n,m,s,shares,w,as.numeric(row$fishing_level),as.numeric(row$dt));results[[row$case]] <- value
  stopifnot(identical(dim(value$fishing_mortality),dim(s)),identical(dim(value$catch_numbers),dim(s)),identical(dim(value$catch_biomass),dim(s)))
  ci_close(value$survivors+value$natural_deaths+colSums(value$catch_numbers),n,1e-12)
  ci_close(sum(value$fleet_catch_numbers),value$total_catch_numbers,1e-12)
  ci_close(sum(value$fleet_catch_biomass),value$total_catch_biomass,1e-12)
  stopifnot(identical(n,ci_vec(row$numbers)),identical(s,ci_mat(row$selectivity)))
}
expected <- ci_read("catch_forward_expected.csv")
for (i in seq_len(nrow(expected))) {row <- expected[i,];ci_close(results[[row$case]][[row$field]],ci_vec(row$expected))}
inputs <- ci_read("catch_curve_cases.csv");curves <- list()
for (i in seq_len(nrow(inputs))) {
  row <- inputs[i,];n <- ci_vec(row$numbers);m <- ci_vec(row$natural);s <- ci_mat(row$selectivity);shares <- ci_vec(row$shares);w <- ci_vec(row$weights)
  levels <- ci_vec(row$levels);dt <- as.numeric(row$dt)
  value <- catch_curve(n,m,s,shares,w,levels,dt);curves[[row$case]] <- value
  stopifnot(identical(value$fishing_levels,levels),identical(dim(value$fleet_catch_numbers),c(length(levels),length(shares))))
  for (j in seq_along(levels)) {
    forward <- catch_at_fishing_level(n,m,s,shares,w,levels[j],dt)
    ci_close(value$total_catch_numbers[j],forward$total_catch_numbers)
    ci_close(value$total_catch_biomass[j],forward$total_catch_biomass)
  }
  stopifnot(all(diff(value$total_catch_numbers[order(levels)]) >= 0))
}
expected <- ci_read("catch_curve_expected.csv")
for (i in seq_len(nrow(expected))) {row <- expected[i,];ci_close(curves[[row$case]][[row$field]],ci_vec(row$expected))}
targets <- ci_read("catch_targets.csv")
for (i in seq_len(nrow(targets))) {
  row <- targets[i,];n <- ci_vec(row$numbers);m <- ci_vec(row$natural);s <- ci_mat(row$selectivity);shares <- ci_vec(row$shares);w <- ci_vec(row$weights)
  target <- as.numeric(row$target);lo <- as.numeric(row$lower);hi <- as.numeric(row$upper);dt <- as.numeric(row$dt)
  atol <- as.numeric(row$catch_tolerance);rtol <- as.numeric(row$relative_tolerance)
  value <- solve_catch_target(n,m,s,shares,w,target,row$catch_type,lo,hi,dt,atol,rtol,as.numeric(row$fishing_tolerance),as.integer(row$max_iterations))
  stopifnot(value$status == row$status,value$converged == (row$status == "converged"),
            abs(value$fishing_level-as.numeric(row$expected_fishing)) <= 2e-8,
            value$residual == value$achieved_catch-target,value$residual_tolerance == atol+rtol*target,
            value$evaluations == 2L+value$iterations,lo <= value$lower,value$lower <= value$fishing_level,
            value$fishing_level <= value$upper,value$upper <= hi,value$catch_lower <= value$catch_upper+1e-10)
  ci_close(value$achieved_catch,as.numeric(row$expected_catch),2e-7)
  if (as.integer(row$expected_iterations) >= 0L) stopifnot(value$iterations == as.integer(row$expected_iterations))
  if (value$converged) stopifnot(abs(value$residual) <= value$residual_tolerance)
  rates <- fishing_mortality_at_age(value$fishing_level*shares,s);independent <- 0
  for (a in seq_along(n)) {
    z <- total_mortality(m[a],rates[,a])
    for (f in seq_len(nrow(rates))) independent <- independent+if (row$catch_type == "numbers")
      baranov_catch_numbers(n[a],rates[f,a],z,dt) else baranov_catch_biomass(n[a],w[a],rates[f,a],z,dt)
  }
  ci_close(value$achieved_catch,independent,1e-10)
}
n <- c(100,50);m <- c(.2,.3);s <- rbind(c(.2,1),c(1,.5));shares <- c(.7,.3);w <- c(1,3)
for (f in c(0,.01,.1,.7,2)) {
  forward <- catch_at_fishing_level(n,m,s,shares,w,f)
  for (metric in c("numbers","biomass")) {
    target <- if (metric == "numbers") forward$total_catch_numbers else forward$total_catch_biomass
    value <- solve_catch_target(n,m,s,shares,w,target,metric,0,3)
    stopifnot(value$converged,abs(value$fishing_level-f) <= 2e-8)
  }
  annual <- annual_population_step(n,m,forward$fishing_mortality,w,c(0,1),0)
  ci_close(forward$total_catch_biomass,annual$total_catch_biomass)
  ci_close(forward$total_catch_numbers,catch_at_fishing_level(n,m/2,s,shares,w,f/2,2)$total_catch_numbers)
}
value <- catch_at_fishing_level(n,m,s,shares,w,.5);value$numbers_at_start[1] <- 999;value$fishing_mortality[1,1] <- 999
stopifnot(identical(n,c(100,50)),identical(s,rbind(c(.2,1),c(1,.5))))
invalid <- list(function() catch_at_fishing_level(numeric(),numeric(),matrix(numeric(),0,1),numeric(),numeric(),0),
  function() catch_at_fishing_level(1,c(0,0),matrix(1,1,1),1,1,0),function() catch_at_fishing_level(1,0,matrix(c(1,2),1),1,1,0),
  function() catch_at_fishing_level(1,0,matrix(-1,1,1),1,1,0),function() catch_at_fishing_level(1,0,matrix(1,1,1),.5,1,0),
  function() catch_at_fishing_level(1,0,matrix(1,1,1),-1,1,0),function() catch_at_fishing_level(1,0,matrix(1,1,1),1,-1,0),
  function() catch_at_fishing_level(1,0,matrix(1,1,1),1,1,-1),function() catch_at_fishing_level(1,0,matrix(1,1,1),1,1,0,-1),
  function() catch_at_fishing_level(0,1e308,matrix(1e308,1,1),1,1,1e308),
  function() catch_at_fishing_level(1e308,0,matrix(1,1,1),1,1e308,1),
  function() catch_curve(1,0,matrix(1,1,1),1,1,numeric()),function() catch_curve(1,0,matrix(1,1,1),1,1,NaN))
for (fn in invalid) stopifnot(inherits(try(fn(),silent=TRUE),"try-error"))
for (changes in list(list(target=-1),list(target=NaN),list(catch_type="weight"),list(catch_type=1),list(fishing_upper=0),
                     list(fishing_lower=-1),list(dt=-1),list(catch_tolerance=-1),list(relative_tolerance=1),
                     list(catch_tolerance=0,relative_tolerance=0),list(fishing_tolerance=0),list(max_iterations=0),
                     list(max_iterations=1.5),list(max_iterations=TRUE),list(target=1e308,catch_tolerance=1e308,relative_tolerance=.9))) {
  args <- list(numbers=100,natural=.2,selectivity=matrix(1,1,1),fleet_shares=1,weights=2,target=50)
  for (name in names(changes)) args[[name]] <- changes[[name]]
  stopifnot(inherits(try(do.call(solve_catch_target,args),silent=TRUE),"try-error"))
}
for (bad in list(TRUE,numeric(),1i,"1")) stopifnot(inherits(try(catch_at_fishing_level(bad,0,matrix(1,1,1),1,1,0),silent=TRUE),"try-error"))
cat("Catch forward/curve references, inversion roots and failure diagnostics passed\n")
