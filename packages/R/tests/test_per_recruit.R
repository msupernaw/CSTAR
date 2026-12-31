source("packages/R/R/population.R")
source("packages/R/R/per_recruit.R")
pr_vec <- function(text) if (text %in% c("","~")) numeric() else as.numeric(strsplit(gsub(";","|",text,fixed=TRUE),"|",fixed=TRUE)[[1L]])
pr_mat <- function(text,ages) if (text == "~") matrix(numeric(),0,ages) else do.call(rbind,lapply(strsplit(text,";",fixed=TRUE)[[1L]],pr_vec))
pr_flat <- function(x) if (is.matrix(x)) as.double(t(x)) else as.double(x)
pr_close <- function(actual,expected,atol=1e-323) {
  actual <- pr_flat(actual);expected <- pr_flat(expected)
  stopifnot(length(actual) == length(expected),all(is.finite(actual)),all(actual >= 0),all(abs(actual-expected) <= atol+1e-12*abs(expected)))
}
pr_read <- function(name) read.csv(file.path("tests/fixtures",name),colClasses="character",na.strings="")
equilibria <- pr_read("per_recruit_equilibrium.csv")
for (i in seq_len(nrow(equilibria))) {
  row <- equilibria[i,]
  fn <- function() equilibrium_numbers_per_recruit(pr_vec(row$total),row$plus_group == "1")
  if (row$expected == "error") stopifnot(inherits(try(fn(),silent=TRUE),"try-error")) else pr_close(fn(),pr_vec(row$expected))
}
inputs <- pr_read("per_recruit_cases.csv");results <- list()
for (i in seq_len(nrow(inputs))) {
  row <- inputs[i,];m <- pr_vec(row$natural);f <- pr_mat(row$fishing,length(m));w <- pr_vec(row$weights);mat <- pr_vec(row$maturity)
  plus <- row$plus_group == "1"
  value <- per_recruit(m,f,w,mat,as.numeric(row$spawn_time),as.numeric(row$female_fraction),plus)
  results[[row$case]] <- value
  stopifnot(identical(dim(value$catch_numbers_per_recruit),dim(f)),identical(dim(value$yield_per_recruit),dim(f)))
  pr_close(advance_numbers_at_age(value$numbers_per_recruit,value$total_mortality,1,plus),value$numbers_per_recruit,1e-12)
  pr_close(sum(value$natural_deaths_per_recruit)+value$total_catch_numbers_per_recruit+value$terminal_outflow_per_recruit,1,1e-12)
}
expected <- pr_read("per_recruit_expected.csv")
for (i in seq_len(nrow(expected))) {
  row <- expected[i,];pr_close(results[[row$case]][[row$field]],pr_vec(row$expected))
}
curves <- list();inputs <- pr_read("spr_curve_cases.csv")
for (i in seq_len(nrow(inputs))) {
  row <- inputs[i,];m <- pr_vec(row$natural);s <- pr_mat(row$selectivity,length(m));shares <- pr_vec(row$shares)
  w <- pr_vec(row$weights);mat <- pr_vec(row$maturity);levels <- pr_vec(row$levels)
  t <- as.numeric(row$spawn_time);ff <- as.numeric(row$female_fraction);plus <- row$plus_group == "1"
  value <- spr_curve(m,s,shares,levels,w,mat,t,ff,plus);curves[[row$case]] <- value
  stopifnot(identical(value$fishing_levels,levels),identical(dim(value$fleet_yield_per_recruit),c(length(levels),length(shares))))
  for (j in seq_along(levels)) {
    f <- fishing_mortality_at_age(levels[j]*shares,s)
    pr_close(value$spr[j],spawning_potential_ratio(m,f,w,mat,t,ff,plus))
    pr_close(sum(value$fleet_yield_per_recruit[j,]),value$total_yield_per_recruit[j],1e-12)
  }
}
expected <- pr_read("spr_curve_expected.csv")
for (i in seq_len(nrow(expected))) {row <- expected[i,];pr_close(curves[[row$case]][[row$field]],pr_vec(row$expected))}
targets <- pr_read("spr_targets.csv")
for (i in seq_len(nrow(targets))) {
  row <- targets[i,];m <- pr_vec(row$natural)
  value <- solve_spr_target(m,pr_mat(row$selectivity,length(m)),pr_vec(row$shares),pr_vec(row$weights),pr_vec(row$maturity),
    as.numeric(row$target),as.numeric(row$lower),as.numeric(row$upper),as.numeric(row$spawn_time),as.numeric(row$female_fraction),
    row$plus_group == "1",as.numeric(row$spr_tolerance),as.numeric(row$fishing_tolerance),as.integer(row$max_iterations))
  stopifnot(value$status == row$status,value$converged == (row$status == "converged"),
            abs(value$fishing_level-as.numeric(row$expected_fishing)) <= 2e-8,
            value$residual == value$spr-value$target,value$evaluations == 2L+value$iterations,
            value$lower <= value$fishing_level,value$fishing_level <= value$upper,value$spr_lower+1e-12 >= value$spr_upper)
  pr_close(value$spr,as.numeric(row$expected_spr),2e-10)
  if (as.integer(row$expected_iterations) >= 0L) stopifnot(value$iterations == as.integer(row$expected_iterations))
  if (value$converged) stopifnot(abs(value$residual) <= as.numeric(row$spr_tolerance))
}
m <- rep(.2,3);f <- rbind(c(.1,.2,.3),c(.05,.1,.15));w <- c(1,2,4);mat <- c(0,.5,1)
value <- per_recruit(m,f,w,mat,.25,.5)
projection <- project_population(rep(0,3),m,f,w,mat,rep(1,300),.25,.5)
pr_close(tail(projection$numbers,1L),value$numbers_per_recruit,1e-10)
pr_close(tail(projection$years,1L)[[1]]$spawning_biomass,value$spawning_biomass_per_recruit,1e-10)
pr_close(tail(projection$years,1L)[[1]]$total_catch_biomass,value$total_yield_per_recruit,1e-10)
pr_close(per_recruit(m,f,2*w,mat,.25,.5)$total_yield_per_recruit,2*value$total_yield_per_recruit)
pr_close(spawning_potential_ratio(m,f,w,mat,.25,.5),spawning_potential_ratio(m,f,w,mat,.25,1))
curve <- spr_curve(m,rbind(c(0,.5,1),c(.2,1,.5)),c(.6,.4),c(0,.1,.5,1),w,mat,.25,.5)
stopifnot(curve$spr[1L] == 1,all(diff(curve$spr) <= 0))
invalid <- list(function() equilibrium_numbers_per_recruit(1,1),function() per_recruit(numeric(),matrix(numeric(),0,1),numeric(),numeric()),
  function() per_recruit(.2,matrix(c(0,0),1),1,1),function() per_recruit(.2,matrix(-1,1,1),1,1),
  function() per_recruit(.2,matrix(numeric(),0,1),-1,1),function() per_recruit(.2,matrix(numeric(),0,1),1,2),
  function() per_recruit(.2,matrix(numeric(),0,1),1,1,1.1),function() per_recruit(.2,matrix(numeric(),0,1),1,1,0,1.1),
  function() per_recruit(0,matrix(numeric(),0,1),1,0),function() spawning_potential_ratio(0,matrix(.2,1,1),1,1),
  function() spawning_potential_ratio(.2,matrix(numeric(),0,1),1,0),function() spawning_potential_ratio(.2,matrix(numeric(),0,1),1,1,0,0),
  function() spr_curve(.2,matrix(1,1,1),.5,c(0,1),1,1),function() spr_curve(.2,matrix(1,1,1),-1,c(0,1),1,1),
  function() spr_curve(.2,matrix(1,1,1),1,numeric(),1,1),function() spr_curve(.2,matrix(1,1,1),1,-1,1,1))
for (changes in list(list(target=0),list(target=1.1),list(fishing_upper=0),list(fishing_lower=-1),list(spr_tolerance=0),
                     list(spr_tolerance=1),list(fishing_tolerance=0),list(max_iterations=0),list(max_iterations=1.5),list(max_iterations=TRUE))) {
  args <- list(natural=.2,selectivity=matrix(1,1,1),fleet_shares=1,weights=2,maturity=1,target=.4)
  for (name in names(changes)) args[[name]] <- changes[[name]]
  stopifnot(inherits(try(do.call(solve_spr_target,args),silent=TRUE),"try-error"))
}
for (fn in invalid) stopifnot(inherits(try(fn(),silent=TRUE),"try-error"))
for (bad in list(TRUE,list(),1i,"1")) stopifnot(inherits(try(equilibrium_numbers_per_recruit(bad),silent=TRUE),"try-error"))
cat("Per-recruit summaries, equilibrium limits, SPR curves and target cases passed\n")
