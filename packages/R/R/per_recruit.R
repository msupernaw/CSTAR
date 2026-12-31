# Native equilibrium per-recruit analysis; requires population.R helpers.
.pr_equilibrium_logs <- function(total,plus_group) {
  .pop_flag(plus_group)
  if (plus_group) .pop_check(tail(total,1L) > 0)
  logs <- numeric(length(total))
  if (length(total) > 1L) for (a in 2:length(total)) logs[a] <- logs[a-1L]-total[a-1L]
  if (plus_group) logs[length(logs)] <- tail(logs,1L)-log(-expm1(-tail(total,1L)))
  logs
}
.pr_logtotal <- function(terms) {
  terms <- terms[terms != -Inf]
  if (length(terms) == 0L) return(-Inf)
  peak <- max(terms)
  peak+log(.pop_sum(exp(terms-peak)))
}
.pr_model <- function(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group) {
  natural <- .pop_vector(natural);weights <- .pop_vector(weights);maturity <- .pop_vector(maturity)
  .pop_check(length(natural) == length(weights) && length(natural) == length(maturity))
  fishing <- .pop_matrix(fishing,length(natural))
  v <- .pop_scalar(spawn_time,female_fraction);spawn_time <- v[1L];female_fraction <- v[2L]
  .pop_check(spawn_time <= 1 && female_fraction <= 1 && all(maturity <= 1))
  total <- vapply(seq_along(natural),function(a) total_mortality(natural[a],fishing[,a]),numeric(1))
  logs <- .pr_equilibrium_logs(total,plus_group)
  numbers <- vapply(logs,.pop_exp,numeric(1))
  positive <- weights > 0 & maturity > 0 & female_fraction > 0
  terms <- logs[positive]+log(weights[positive])+log(maturity[positive])+log(female_fraction)-total[positive]*spawn_time
  list(natural=natural,fishing=fishing,weights=weights,maturity=maturity,total=total,logs=logs,numbers=numbers,log_spawning=.pr_logtotal(terms))
}
.pr_summary <- function(model,plus_group) {
  n <- length(model$total);nf <- nrow(model$fishing)
  catch_logs <- yield_logs <- matrix(-Inf,nrow=nf,ncol=n)
  for (f in seq_len(nf)) for (a in seq_len(n)) {
    catch_logs[f,a] <- model$logs[a]+.pop_loss_log(1,model$fishing[f,a],model$total[a],1)
    if (model$weights[a] > 0) yield_logs[f,a] <- catch_logs[f,a]+log(model$weights[a])
  }
  catches <- matrix(vapply(as.double(catch_logs),.pop_exp,numeric(1)),nf,n)
  yields <- matrix(vapply(as.double(yield_logs),.pop_exp,numeric(1)),nf,n)
  positive <- model$weights > 0
  list(numbers_per_recruit=model$numbers,total_mortality=model$total,
       survivors_per_recruit=vapply(model$logs-model$total,.pop_exp,numeric(1)),
       natural_deaths_per_recruit=vapply(seq_len(n),function(a) .pop_exp(model$logs[a]+.pop_loss_log(1,model$natural[a],model$total[a],1)),numeric(1)),
       catch_numbers_per_recruit=catches,yield_per_recruit=yields,
       fleet_catch_numbers_per_recruit=vapply(seq_len(nf),function(f) .pop_exp(.pr_logtotal(catch_logs[f,])),numeric(1)),
       fleet_yield_per_recruit=vapply(seq_len(nf),function(f) .pop_exp(.pr_logtotal(yield_logs[f,])),numeric(1)),
       total_catch_numbers_per_recruit=.pop_exp(.pr_logtotal(as.double(catch_logs))),
       total_yield_per_recruit=.pop_exp(.pr_logtotal(as.double(yield_logs))),
       biomass_per_recruit=.pop_exp(.pr_logtotal(model$logs[positive]+log(model$weights[positive]))),
       spawning_biomass_per_recruit=.pop_exp(model$log_spawning),
       terminal_outflow_per_recruit=if (plus_group) 0 else .pop_exp(tail(model$logs-model$total,1L)))
}
equilibrium_numbers_per_recruit <- function(total,plus_group=TRUE) {
  total <- .pop_vector(total)
  vapply(.pr_equilibrium_logs(total,plus_group),.pop_exp,numeric(1))
}
per_recruit <- function(natural,fishing,weights,maturity,spawn_time=0,female_fraction=1,plus_group=TRUE) {
  .pr_summary(.pr_model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group),plus_group)
}
.pr_baseline <- function(natural,weights,maturity,spawn_time,female_fraction,plus_group) {
  value <- .pr_model(natural,matrix(numeric(),0,length(natural)),weights,maturity,spawn_time,female_fraction,plus_group)$log_spawning
  .pop_check(.pop_exp(value) > 0)
  value
}
.pr_ratio <- function(value,baseline) min(1,.pop_exp(value-baseline))
spawning_potential_ratio <- function(natural,fishing,weights,maturity,spawn_time=0,female_fraction=1,plus_group=TRUE) {
  natural <- .pop_vector(natural);weights <- .pop_vector(weights);maturity <- .pop_vector(maturity)
  baseline <- .pr_baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group)
  .pr_ratio(.pr_model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group)$log_spawning,baseline)
}
.pr_mix <- function(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group) {
  natural <- .pop_vector(natural);weights <- .pop_vector(weights);maturity <- .pop_vector(maturity)
  selectivity <- .pop_matrix(selectivity,length(natural));shares <- .pop_vector(fleet_shares)
  .pop_check(length(shares) == nrow(selectivity) && abs(.pop_sum(shares)-1) <= 1e-12)
  list(natural=natural,selectivity=selectivity,shares=shares,weights=weights,maturity=maturity,
       baseline=.pr_baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group))
}
.pr_fishing <- function(level,selectivity,shares) {
  result <- selectivity
  for (f in seq_len(nrow(result))) for (a in seq_len(ncol(result)))
    result[f,a] <- if (level > 0 && shares[f] > 0 && selectivity[f,a] > 0)
      .pop_exp(log(level)+log(shares[f])+log(selectivity[f,a])) else 0
  result
}
spr_curve <- function(natural,selectivity,fleet_shares,fishing_levels,weights,maturity,spawn_time=0,female_fraction=1,plus_group=TRUE) {
  mix <- .pr_mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group)
  levels <- .pop_vector(fishing_levels)
  ratios <- spawning <- yields <- numeric(length(levels));fleet_yields <- matrix(0,length(levels),length(mix$shares))
  for (i in seq_along(levels)) {
    model <- .pr_model(mix$natural,.pr_fishing(levels[i],mix$selectivity,mix$shares),mix$weights,mix$maturity,spawn_time,female_fraction,plus_group)
    value <- .pr_summary(model,plus_group)
    ratios[i] <- .pr_ratio(model$log_spawning,mix$baseline);spawning[i] <- value$spawning_biomass_per_recruit
    yields[i] <- value$total_yield_per_recruit;fleet_yields[i,] <- value$fleet_yield_per_recruit
  }
  list(fishing_levels=levels,spr=ratios,spawning_biomass_per_recruit=spawning,total_yield_per_recruit=yields,fleet_yield_per_recruit=fleet_yields)
}
solve_spr_target <- function(natural,selectivity,fleet_shares,weights,maturity,target,fishing_lower=0,fishing_upper=10,
                             spawn_time=0,female_fraction=1,plus_group=TRUE,spr_tolerance=1e-10,fishing_tolerance=1e-10,max_iterations=200) {
  v <- .pop_scalar(target,fishing_lower,fishing_upper,spr_tolerance,fishing_tolerance,max_iterations)
  target <- v[1L];lo <- v[2L];hi <- v[3L];stol <- v[4L];ftol <- v[5L];max_iterations <- v[6L]
  .pop_check(target > 0 && target <= 1 && hi > lo && stol > 0 && stol < 1 && ftol > 0 &&
               max_iterations >= 1 && max_iterations == floor(max_iterations) && max_iterations <= .Machine$integer.max)
  mix <- .pr_mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group)
  evaluate <- function(level) .pr_ratio(.pr_model(mix$natural,.pr_fishing(level,mix$selectivity,mix$shares),mix$weights,mix$maturity,spawn_time,female_fraction,plus_group)$log_spawning,mix$baseline)
  ls <- evaluate(lo);hs <- evaluate(hi);evaluations <- 2L
  result <- function(status,iterations,level=NULL,value=NULL) {
    if (is.null(level)) {
      if (abs(ls-target) <= abs(hs-target)) {level <- lo;value <- ls} else {level <- hi;value <- hs}
    }
    list(fishing_level=level,spr=value,target=target,residual=value-target,iterations=iterations,evaluations=evaluations,
         lower=lo,upper=hi,spr_lower=ls,spr_upper=hs,converged=status == "converged",status=status)
  }
  if (abs(ls-target) <= stol) return(result("converged",0L,lo,ls))
  if (abs(hs-target) <= stol) return(result("converged",0L,hi,hs))
  if (ls < target || hs > target) return(result("not_bracketed",0L))
  for (iteration in seq_len(as.integer(max_iterations))) {
    middle <- lo+(hi-lo)/2
    if (hi-lo <= ftol*max(1,lo,hi) || middle == lo || middle == hi) return(result("fishing_tolerance",iteration-1L))
    value <- evaluate(middle);evaluations <- evaluations+1L
    if (abs(value-target) <= stol) return(result("converged",iteration,middle,value))
    if (value > target) {lo <- middle;ls <- value} else {hi <- middle;hs <- value}
  }
  result("max_iterations",as.integer(max_iterations))
}
