# Native deterministic recruitment; equations and units in specs/recruitment.md.
.sr_inputs <- function(...) {
  values <- list(...)
  valid <- vapply(values, function(x) is.numeric(x) && !is.complex(x) &&
                    length(x) == 1L && is.finite(x), logical(1))
  if (!all(valid)) stop("Expected finite real scalars")
  vapply(values, as.double, numeric(1))
}
.sr_check <- function(condition) {
  if (!isTRUE(condition)) stop("Input or result outside the recruitment model domain")
}
.sr_exp <- function(x) {
  value <- exp(x); .sr_check(is.finite(value)); value
}
.sr_softplus <- function(x) max(x, 0) + log1p(exp(-abs(x)))
.sr_logadd <- function(x, y) max(x, y) + log1p(exp(-abs(x - y)))
.sr_s0 <- function(r0, phi0) {
  .sr_check(r0 > 0 && phi0 > 0)
  value <- r0 * phi0
  .sr_check(is.finite(value) && value > 0)
  value
}
constant_recruitment <- function(r0) {
  r0 <- .sr_inputs(r0)[1L]
  .sr_check(r0 >= 0)
  r0
}
beverton_holt <- function(alpha, beta, spawning) {
  v <- .sr_inputs(alpha, beta, spawning)
  alpha <- v[1L]; beta <- v[2L]; spawning <- v[3L]
  .sr_check(alpha > 0 && beta > 0 && spawning >= 0)
  if (spawning == 0) return(0)
  .sr_exp(log(alpha) - .sr_softplus(log(beta) - log(spawning)))
}
beverton_holt_steepness <- function(r0, phi0, h, spawning) {
  v <- .sr_inputs(r0, phi0, h, spawning)
  r0 <- v[1L]; phi0 <- v[2L]; h <- v[3L]; spawning <- v[4L]
  s0 <- .sr_s0(r0, phi0)
  .sr_check(h >= 0.2 && h < 1 && spawning >= 0)
  if (spawning == 0) return(0)
  if (h == 0.2) return(.sr_exp(log(spawning) - log(phi0)))
  denominator <- .sr_logadd(log1p(-h) + log(s0), log(5 * (h - 0.2)) + log(spawning))
  .sr_exp(log(r0) + log(4 * h) + log(spawning) - denominator)
}
ricker <- function(alpha, beta, spawning) {
  v <- .sr_inputs(alpha, beta, spawning)
  alpha <- v[1L]; beta <- v[2L]; spawning <- v[3L]
  .sr_check(alpha > 0 && beta >= 0 && spawning >= 0)
  if (spawning == 0) return(0)
  .sr_exp(log(alpha) + log(spawning) - beta * spawning)
}
ricker_equilibrium <- function(r0, phi0, productivity, spawning) {
  v <- .sr_inputs(r0, phi0, productivity, spawning)
  r0 <- v[1L]; phi0 <- v[2L]; productivity <- v[3L]; spawning <- v[4L]
  s0 <- .sr_s0(r0, phi0)
  .sr_check(productivity >= 0 && spawning >= 0)
  if (spawning == 0) return(0)
  adjustment <- 0
  if (productivity != 0) {
    depletion_difference <- (spawning - s0) / s0
    if (is.finite(depletion_difference)) {
      adjustment <- -productivity * depletion_difference
    } else {
      log_density <- log(productivity) + log(spawning) - log(s0)
      density <- if (log_density <= 709) exp(log_density) else Inf
      adjustment <- productivity - density
    }
  }
  .sr_exp(log(spawning) - log(phi0) + adjustment)
}
ricker_steepness <- function(r0, phi0, h, spawning) {
  v <- .sr_inputs(r0, phi0, h, spawning)
  r0 <- v[1L]; phi0 <- v[2L]; h <- v[3L]; spawning <- v[4L]
  .sr_check(h >= 0.2)
  log_ratio <- if (h < 1) log1p((h - 0.2) / 0.2) else log(h) + log(5)
  ricker_equilibrium(r0, phi0, log_ratio / 0.8, spawning)
}
beverton_holt_dep <- function(alpha, beta, exponent, spawning) {
  v <- .sr_inputs(alpha, beta, exponent, spawning)
  alpha <- v[1L]; beta <- v[2L]; exponent <- v[3L]; spawning <- v[4L]
  .sr_check(alpha > 0 && beta > 0 && exponent >= 1 && spawning >= 0)
  if (spawning == 0) return(0)
  .sr_exp(log(alpha) - .sr_softplus(log(beta) - exponent * log(spawning)))
}
shepherd <- function(alpha, beta, exponent, spawning) {
  v <- .sr_inputs(alpha, beta, exponent, spawning)
  alpha <- v[1L]; beta <- v[2L]; exponent <- v[3L]; spawning <- v[4L]
  .sr_check(alpha > 0 && beta > 0 && exponent > 0 && spawning >= 0)
  if (spawning == 0) return(0)
  penalty <- .sr_softplus(exponent * (log(spawning) - log(beta)))
  .sr_exp(log(alpha) + log(spawning) - penalty)
}
deriso <- function(alpha, beta, shape, spawning) {
  v <- .sr_inputs(alpha, beta, shape, spawning)
  alpha <- v[1L]; beta <- v[2L]; shape <- v[3L]; spawning <- v[4L]
  .sr_check(alpha > 0 && beta >= 0 && spawning >= 0)
  if (shape == 0) return(ricker(alpha, beta, spawning))
  if (spawning == 0) return(0)
  if (beta == 0) return(.sr_exp(log(alpha) + log(spawning)))
  density <- beta * spawning
  log_u <- log(abs(shape)) + log(beta) + log(spawning)
  if (log_u < -18) {
    t <- sign(shape) * exp(log_u)
    adjustment <- -density * (1 + t / 2 + t * t / 3)
  } else if (shape > 0) {
    t <- shape * density
    if (!(is.finite(t) && t > 0)) t <- if (log_u <= 709) exp(log_u) else Inf
    .sr_check(t <= 1)
    if (t == 1) return(0)
    adjustment <- log1p(-t) / shape
  } else {
    adjustment <- -.sr_softplus(log_u) / abs(shape)
  }
  .sr_exp(log(alpha) + log(spawning) + adjustment)
}
