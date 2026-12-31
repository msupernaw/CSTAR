# Native fixed-abundance catch inversion; population.R supplies numerical kernels.
.ci_logtotal <- function(terms) {
  terms <- terms[terms != -Inf]
  if (length(terms) == 0L) return(-Inf)
  peak <- max(terms)
  peak+log(.pop_sum(exp(terms-peak)))
}
.ci_setup <- function(numbers,natural,selectivity,fleet_shares,weights,dt) {
  numbers <- .pop_vector(numbers);natural <- .pop_vector(natural);weights <- .pop_vector(weights)
  .pop_check(length(numbers) == length(natural) && length(numbers) == length(weights))
  selectivity <- .pop_matrix(selectivity,length(numbers));shares <- .pop_vector(fleet_shares)
  .pop_check(length(shares) == nrow(selectivity) && abs(.pop_sum(shares)-1) <= 1e-12)
  list(numbers=numbers,natural=natural,selectivity=selectivity,shares=shares,weights=weights,dt=.pop_scalar(dt)[1L])
}
.ci_state <- function(input,level) {
  fishing <- input$selectivity
  for (f in seq_len(nrow(fishing))) for (a in seq_len(ncol(fishing)))
    fishing[f,a] <- if (level > 0 && input$shares[f] > 0 && input$selectivity[f,a] > 0)
      .pop_exp(log(level)+log(input$shares[f])+log(input$selectivity[f,a])) else 0
  total <- vapply(seq_along(input$numbers),function(a) total_mortality(input$natural[a],fishing[,a]),numeric(1))
  counts <- biomass <- matrix(-Inf,nrow(fishing),ncol(fishing))
  for (f in seq_len(nrow(fishing))) for (a in seq_len(ncol(fishing))) {
    counts[f,a] <- .pop_loss_log(input$numbers[a],fishing[f,a],total[a],input$dt)
    if (input$weights[a] > 0) biomass[f,a] <- counts[f,a]+log(input$weights[a])
  }
  list(fishing=fishing,total=total,counts=counts,biomass=biomass)
}
.ci_aggregate <- function(logs) .pop_exp(.ci_logtotal(as.double(logs)))
.ci_summary <- function(input,level,state) {
  ages <- length(input$numbers);nf <- nrow(state$fishing)
  counts <- biomass <- matrix(0,nf,ages)
  for (f in seq_len(nf)) for (a in seq_len(ages)) {
    counts[f,a] <- min(input$numbers[a],.pop_exp(state$counts[f,a]))
    biomass[f,a] <- .pop_exp(state$biomass[f,a])
  }
  list(fishing_level=level,dt=input$dt,numbers_at_start=input$numbers,fishing_mortality=state$fishing,total_mortality=state$total,
       survivors=vapply(seq_len(ages),function(a) survivors_at_time(input$numbers[a],state$total[a],input$dt),numeric(1)),
       natural_deaths=vapply(seq_len(ages),function(a) min(input$numbers[a],.pop_exp(.pop_loss_log(input$numbers[a],input$natural[a],state$total[a],input$dt))),numeric(1)),
       catch_numbers=counts,catch_biomass=biomass,
       fleet_catch_numbers=vapply(seq_len(nf),function(f) .pop_exp(.ci_logtotal(state$counts[f,])),numeric(1)),
       fleet_catch_biomass=vapply(seq_len(nf),function(f) .pop_exp(.ci_logtotal(state$biomass[f,])),numeric(1)),
       total_catch_numbers=.ci_aggregate(state$counts),total_catch_biomass=.ci_aggregate(state$biomass))
}
catch_at_fishing_level <- function(numbers,natural,selectivity,fleet_shares,weights,fishing_level,dt=1) {
  input <- .ci_setup(numbers,natural,selectivity,fleet_shares,weights,dt)
  level <- .pop_scalar(fishing_level)[1L]
  .ci_summary(input,level,.ci_state(input,level))
}
catch_curve <- function(numbers,natural,selectivity,fleet_shares,weights,fishing_levels,dt=1) {
  input <- .ci_setup(numbers,natural,selectivity,fleet_shares,weights,dt);levels <- .pop_vector(fishing_levels)
  counts <- biomass <- numeric(length(levels));fleet_counts <- fleet_biomass <- matrix(0,length(levels),length(input$shares))
  for (i in seq_along(levels)) {
    value <- .ci_summary(input,levels[i],.ci_state(input,levels[i]))
    counts[i] <- value$total_catch_numbers;biomass[i] <- value$total_catch_biomass
    fleet_counts[i,] <- value$fleet_catch_numbers;fleet_biomass[i,] <- value$fleet_catch_biomass
  }
  list(fishing_levels=levels,total_catch_numbers=counts,total_catch_biomass=biomass,fleet_catch_numbers=fleet_counts,fleet_catch_biomass=fleet_biomass)
}
.ci_limit_log <- function(input,type) {
  if (input$dt == 0) return(-Inf)
  terms <- numeric()
  for (a in seq_along(input$numbers)) {
    active <- any(input$shares > 0 & input$selectivity[,a] > 0)
    if (active && input$numbers[a] > 0 && (type == "numbers" || input$weights[a] > 0))
      terms <- c(terms,log(input$numbers[a])+if (type == "biomass") log(input$weights[a]) else 0)
  }
  .ci_logtotal(terms)
}
solve_catch_target <- function(numbers,natural,selectivity,fleet_shares,weights,target,catch_type="numbers",
                               fishing_lower=0,fishing_upper=10,dt=1,catch_tolerance=1e-8,relative_tolerance=1e-10,
                               fishing_tolerance=1e-12,max_iterations=200) {
  .pop_check(is.character(catch_type) && length(catch_type) == 1L && !is.na(catch_type) && catch_type %in% c("numbers","biomass"))
  v <- .pop_scalar(target,fishing_lower,fishing_upper,catch_tolerance,relative_tolerance,fishing_tolerance,max_iterations)
  target <- v[1L];lo <- v[2L];hi <- v[3L];atol <- v[4L];rtol <- v[5L];ftol <- v[6L];max_iterations <- v[7L]
  .pop_check(hi > lo && rtol < 1 && (atol > 0 || rtol > 0) && ftol > 0 && max_iterations >= 1 &&
               max_iterations == floor(max_iterations) && max_iterations <= .Machine$integer.max)
  tolerance <- atol+rtol*target;.pop_check(is.finite(tolerance))
  input <- .ci_setup(numbers,natural,selectivity,fleet_shares,weights,dt)
  evaluate <- function(level) {
    state <- .ci_state(input,level)
    .ci_aggregate(if (catch_type == "numbers") state$counts else state$biomass)
  }
  lc <- evaluate(lo);hc <- evaluate(hi);evaluations <- 2L
  result <- function(status,iterations,level=NULL,value=NULL) {
    if (is.null(level)) {
      if (abs(lc-target) <= abs(hc-target)) {level <- lo;value <- lc} else {level <- hi;value <- hc}
    }
    list(fishing_level=level,achieved_catch=value,target=target,catch_type=catch_type,residual=value-target,residual_tolerance=tolerance,
         iterations=iterations,evaluations=evaluations,lower=lo,upper=hi,catch_lower=lc,catch_upper=hc,converged=status == "converged",status=status)
  }
  limit <- .ci_limit_log(input,catch_type)
  if (limit == -Inf) return(result(if (target == 0) "non_identifiable" else "target_above_limit",0L))
  if (target > 0 && log(target)-limit > 1e-12) return(result("target_above_limit",0L))
  if (abs(lc-target) <= tolerance) return(result("converged",0L,lo,lc))
  if (abs(hc-target) <= tolerance) return(result("converged",0L,hi,hc))
  if (target < lc || target > hc) return(result("not_bracketed",0L))
  for (iteration in seq_len(as.integer(max_iterations))) {
    middle <- lo+(hi-lo)/2
    if (hi-lo <= ftol*max(1,lo,hi) || middle == lo || middle == hi) return(result("fishing_tolerance",iteration-1L))
    value <- evaluate(middle);evaluations <- evaluations+1L
    if (abs(value-target) <= tolerance) return(result("converged",iteration,middle,value))
    if (value < target) {lo <- middle;lc <- value} else {hi <- middle;hc <- value}
  }
  result("max_iterations",as.integer(max_iterations))
}
