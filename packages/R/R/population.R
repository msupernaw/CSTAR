# Continuous mortality and annual age accounting; see specs/population.md.
.pop_check <- function(condition) {
  if (!isTRUE(condition)) stop("Input or result outside the population model domain")
}
.pop_scalar <- function(...) {
  values <- list(...)
  valid <- vapply(values,function(x) is.numeric(x) && !is.complex(x) && length(x) == 1L &&
                    is.finite(x) && x >= 0,logical(1))
  .pop_check(all(valid))
  vapply(values,as.double,numeric(1),USE.NAMES=FALSE)
}
.pop_vector <- function(values,empty=FALSE) {
  .pop_check(is.numeric(values) && !is.complex(values) && is.null(dim(values)) &&
               (empty || length(values) > 0) && all(is.finite(values)) && all(values >= 0))
  as.double(values)
}
.pop_matrix <- function(values,columns=NULL) {
  .pop_check(is.matrix(values) && is.numeric(values) && !is.complex(values) && ncol(values) > 0 &&
               all(is.finite(values)) && all(values >= 0))
  if (!is.null(columns)) .pop_check(ncol(values) == columns)
  matrix(as.double(values),nrow=nrow(values),ncol=ncol(values))
}
.pop_flag <- function(value) .pop_check(is.logical(value) && length(value) == 1L && !is.na(value))
.pop_sum <- function(values) {value <- sum(values);.pop_check(is.finite(value));value}
.pop_exp <- function(value) {result <- exp(value);.pop_check(is.finite(result));result}
.pop_logsum <- function(terms) {
  terms <- terms[terms != -Inf]
  if (length(terms) == 0L) return(0)
  maximum <- max(terms)
  .pop_exp(maximum+log(.pop_sum(exp(terms-maximum))))
}
.pop_catch_inputs <- function(numbers,fishing,total,dt) {
  values <- .pop_scalar(numbers,fishing,total,dt)
  .pop_check(values[2L] <= values[3L])
  values
}
.pop_loss_log <- function(numbers,rate,total,dt) {
  if (numbers == 0 || rate == 0 || dt == 0) return(-Inf)
  u <- total*dt
  if (u < 1e-8) {
    correction <- log1p(-u/2+u*u/6-u*u*u/24)
    value <- log(numbers)+log(rate)+log(dt)+correction
  } else value <- log(numbers)+(log(rate)-log(total))+log(-expm1(-u))
  min(log(numbers),value)
}
total_mortality <- function(natural,fishing_rates) {
  natural <- .pop_scalar(natural)[1L]
  fishing_rates <- .pop_vector(fishing_rates,TRUE)
  .pop_sum(c(natural,fishing_rates))
}
survivors_at_time <- function(numbers,total,time) {
  v <- .pop_scalar(numbers,total,time);numbers <- v[1L];total <- v[2L];time <- v[3L]
  if (numbers == 0 || total == 0 || time == 0) return(numbers)
  min(numbers,.pop_exp(log(numbers)-total*time))
}
baranov_catch_numbers <- function(numbers,fishing,total,dt) {
  v <- .pop_catch_inputs(numbers,fishing,total,dt)
  numbers <- v[1L];fishing <- v[2L];total <- v[3L];dt <- v[4L]
  min(numbers,.pop_exp(.pop_loss_log(numbers,fishing,total,dt)))
}
baranov_catch_biomass <- function(numbers,weight,fishing,total,dt) {
  weight <- .pop_scalar(weight)[1L]
  v <- .pop_catch_inputs(numbers,fishing,total,dt)
  numbers <- v[1L];fishing <- v[2L];total <- v[3L];dt <- v[4L]
  if (weight == 0) return(0)
  .pop_exp(.pop_loss_log(numbers,fishing,total,dt)+log(weight))
}
mortality_partition <- function(numbers,natural,fishing_rates,dt) {
  v <- .pop_scalar(numbers,natural,dt);numbers <- v[1L];natural <- v[2L];dt <- v[3L]
  fishing_rates <- .pop_vector(fishing_rates,TRUE)
  total <- total_mortality(natural,fishing_rates)
  list(total_mortality=total,survivors=survivors_at_time(numbers,total,dt),
       natural_deaths=baranov_catch_numbers(numbers,natural,total,dt),
       fleet_catch_numbers=vapply(fishing_rates,function(f) baranov_catch_numbers(numbers,f,total,dt),numeric(1)))
}
fishing_mortality_at_age <- function(fleet_rates,selectivity) {
  fleet_rates <- .pop_vector(fleet_rates,TRUE);selectivity <- .pop_matrix(selectivity)
  .pop_check(length(fleet_rates) == nrow(selectivity))
  result <- selectivity
  for (f in seq_len(nrow(result))) result[f,] <- fleet_rates[f]*result[f,]
  .pop_check(all(is.finite(result)))
  result
}
advance_numbers_at_age <- function(numbers,total,recruitment,plus_group=TRUE) {
  numbers <- .pop_vector(numbers);total <- .pop_vector(total);recruitment <- .pop_scalar(recruitment)[1L]
  .pop_check(length(numbers) == length(total));.pop_flag(plus_group)
  survivors <- vapply(seq_along(numbers),function(a) survivors_at_time(numbers[a],total[a],1),numeric(1))
  result <- c(recruitment,head(survivors,-1L))
  if (plus_group) result[length(result)] <- .pop_sum(c(tail(result,1L),tail(survivors,1L)))
  result
}
population_biomass <- function(numbers,weights) {
  numbers <- .pop_vector(numbers);weights <- .pop_vector(weights)
  .pop_check(length(numbers) == length(weights))
  positive <- numbers > 0 & weights > 0
  .pop_logsum(log(numbers[positive])+log(weights[positive]))
}
spawning_biomass <- function(numbers,weights,maturity,total,spawn_time,female_fraction=1) {
  numbers <- .pop_vector(numbers);weights <- .pop_vector(weights)
  maturity <- .pop_vector(maturity);total <- .pop_vector(total)
  v <- .pop_scalar(spawn_time,female_fraction);spawn_time <- v[1L];female_fraction <- v[2L]
  .pop_check(length(numbers) == length(weights) && length(numbers) == length(maturity) && length(numbers) == length(total))
  .pop_check(spawn_time <= 1 && female_fraction <= 1 && all(maturity <= 1))
  if (female_fraction == 0) return(0)
  positive <- numbers > 0 & weights > 0 & maturity > 0
  .pop_logsum(log(numbers[positive])+log(weights[positive])+log(maturity[positive])+log(female_fraction)-total[positive]*spawn_time)
}
annual_population_step <- function(numbers,natural,fishing,weights,maturity,recruitment,
                                   spawn_time=0,female_fraction=1,plus_group=TRUE) {
  numbers <- .pop_vector(numbers);natural <- .pop_vector(natural)
  weights <- .pop_vector(weights);maturity <- .pop_vector(maturity)
  ages <- length(numbers)
  .pop_check(length(natural) == ages && length(weights) == ages && length(maturity) == ages)
  fishing <- .pop_matrix(fishing,ages)
  v <- .pop_scalar(recruitment,spawn_time,female_fraction)
  recruitment <- v[1L];spawn_time <- v[2L];female_fraction <- v[3L]
  .pop_flag(plus_group);.pop_check(spawn_time <= 1 && female_fraction <= 1 && all(maturity <= 1))
  totals <- vapply(seq_len(ages),function(a) total_mortality(natural[a],fishing[,a]),numeric(1))
  survivors <- vapply(seq_len(ages),function(a) survivors_at_time(numbers[a],totals[a],1),numeric(1))
  natural_deaths <- vapply(seq_len(ages),function(a) baranov_catch_numbers(numbers[a],natural[a],totals[a],1),numeric(1))
  catches <- biomass <- matrix(0,nrow=nrow(fishing),ncol=ages)
  for (f in seq_len(nrow(fishing))) for (a in seq_len(ages)) {
    catches[f,a] <- baranov_catch_numbers(numbers[a],fishing[f,a],totals[a],1)
    biomass[f,a] <- baranov_catch_biomass(numbers[a],weights[a],fishing[f,a],totals[a],1)
  }
  list(numbers_at_start=numbers,total_mortality=totals,survivors=survivors,natural_deaths=natural_deaths,
       catch_numbers=catches,catch_biomass=biomass,total_catch_numbers=.pop_sum(catches),
       total_catch_biomass=.pop_sum(biomass),biomass_start=population_biomass(numbers,weights),
       spawning_biomass=spawning_biomass(numbers,weights,maturity,totals,spawn_time,female_fraction),
       terminal_outflow=if (plus_group) 0 else tail(survivors,1L),
       numbers_next=advance_numbers_at_age(numbers,totals,recruitment,plus_group),recruitment=recruitment)
}
project_population <- function(numbers,natural,fishing,weights,maturity,recruitments,
                               spawn_time=0,female_fraction=1,plus_group=TRUE) {
  current <- .pop_vector(numbers);recruitments <- .pop_vector(recruitments)
  natural <- .pop_vector(natural);fishing <- .pop_matrix(fishing,length(current))
  weights <- .pop_vector(weights);maturity <- .pop_vector(maturity)
  history <- matrix(0,nrow=length(recruitments)+1L,ncol=length(current));history[1L,] <- current
  years <- vector("list",length(recruitments))
  for (y in seq_along(recruitments)) {
    step <- annual_population_step(current,natural,fishing,weights,maturity,recruitments[y],spawn_time,female_fraction,plus_group)
    years[[y]] <- step;current <- step$numbers_next;history[y+1L,] <- current
  }
  list(numbers=history,years=years)
}
