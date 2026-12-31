# Native life-history routines; see specs/life_history.md for equations and units.
.cstar_finite <- function(...) {
  values <- list(...)
  valid <- vapply(values, function(x) is.numeric(x) && !is.complex(x) &&
                    length(x) == 1L && is.finite(x), logical(1))
  if (!all(valid)) stop("Expected finite real scalars")
}
.cstar_require <- function(condition) {
  if (!isTRUE(condition)) stop("Input or result outside the documented domain")
}
.cstar_result <- function(x) {
  .cstar_require(is.finite(x))
  x
}
.cstar_exp <- function(x) .cstar_result(exp(x))
.cstar_scaled_difference <- function(x, y, scale) {
  x <- as.double(x); y <- as.double(y); scale <- as.double(scale)
  difference <- x - y
  if (is.finite(difference)) scale * difference else scale * x - scale * y
}
.cstar_standardize <- function(x, mean, sd) {
  x <- as.double(x); mean <- as.double(mean); sd <- as.double(sd)
  difference <- x - mean
  if (is.finite(x) && !is.finite(difference)) return(x / sd - mean / sd)
  difference / sd
}
.cstar_sigmoid <- function(x) {
  if (x >= 0) return(1 / (1 + exp(-x)))
  z <- exp(x)
  z / (1 + z)
}
.cstar_bounds <- function(lower, upper) {
  valid <- vapply(list(lower, upper), function(x) is.numeric(x) &&
                    !is.complex(x) && length(x) == 1L && !is.na(x), logical(1))
  .cstar_require(all(valid) && lower < upper)
}
.cstar_normal_interval <- function(lo, hi) {
  if (lo >= 0) return(max(0, pnorm(lo, lower.tail = FALSE) - pnorm(hi, lower.tail = FALSE)))
  if (hi <= 0) return(max(0, pnorm(hi) - pnorm(lo)))
  max(0, 1 - pnorm(lo) - pnorm(hi, lower.tail = FALSE))
}

von_bertalanffy_update <- function(linf, k, length, dt) {
  .cstar_finite(linf, k, length, dt)
  linf <- as.double(linf)
  k <- as.double(k)
  length <- as.double(length)
  dt <- as.double(dt)
  .cstar_require(linf > 0 && k >= 0 && length >= 0 && length <= linf && dt >= 0)
  length + (linf - length) * -expm1(-k * dt)
}
von_bertalanffy_age <- function(linf, k, t0, length) {
  .cstar_finite(linf, k, t0, length)
  linf <- as.double(linf)
  k <- as.double(k)
  t0 <- as.double(t0)
  length <- as.double(length)
  .cstar_require(linf > 0 && k > 0 && length >= 0 && length < linf)
  .cstar_result(t0 - log1p(-length / linf) / k)
}
von_bertalanffy_rate <- function(linf, k, t0, age) {
  von_bertalanffy(linf, k, t0, age)
  if (k == 0) return(0)
  .cstar_exp(log(linf) + log(k) - .cstar_scaled_difference(age, t0, k))
}
gompertz_growth <- function(linf, k, ti, age) {
  .cstar_finite(linf, k, ti, age)
  linf <- as.double(linf)
  k <- as.double(k)
  ti <- as.double(ti)
  age <- as.double(age)
  .cstar_require(linf > 0 && k >= 0)
  z <- if (k == 0) 0 else -.cstar_scaled_difference(age, ti, k)
  if (z > 709) return(0)
  linf * exp(-exp(z))
}
logistic_growth <- function(linf, k, ti, age) {
  .cstar_finite(linf, k, ti, age)
  linf <- as.double(linf)
  k <- as.double(k)
  ti <- as.double(ti)
  age <- as.double(age)
  .cstar_require(linf > 0 && k >= 0)
  linf * .cstar_sigmoid(if (k == 0) 0 else .cstar_scaled_difference(age, ti, k))
}
richards_growth <- function(linf, k, ti, shape, age) {
  .cstar_finite(linf, k, ti, shape, age)
  linf <- as.double(linf)
  k <- as.double(k)
  ti <- as.double(ti)
  shape <- as.double(shape)
  age <- as.double(age)
  .cstar_require(linf > 0 && k >= 0 && shape > 0)
  z <- log(shape) + if (k == 0) 0 else -.cstar_scaled_difference(age, ti, k)
  if (z < -36) return(gompertz_growth(linf, k, ti, age))
  softplus <- max(z, 0) + log1p(exp(-abs(z)))
  linf * exp(-softplus / shape)
}
schnute_growth <- function(y1, y2, t1, t2, a, b, age) {
  .cstar_finite(y1, y2, t1, t2, a, b, age)
  y1 <- as.double(y1)
  y2 <- as.double(y2)
  t1 <- as.double(t1)
  t2 <- as.double(t2)
  a <- as.double(a)
  b <- as.double(b)
  age <- as.double(age)
  .cstar_require(y1 > 0 && y2 >= y1 && t1 < t2 && age >= t1 && age <= t2 && a >= 0)
  span <- .cstar_result(t2 - t1)
  if (age == t1 || y1 == y2) return(y1)
  if (age == t2) return(y2)
  f <- if (a == 0 || a * span == 0) (age - t1) / span else -expm1(-a * (age - t1)) / -expm1(-a * span)
  if (f == 0) return(y1)
  if (f == 1) return(y2)
  delta <- .cstar_result(b * (log(y2) - log(y1)))
  if (b == 0) {
    log_y <- (1 - f) * log(y1) + f * log(y2)
  } else if (abs(delta) < 1e-8) {
    log_ratio <- log(y2) - log(y1)
    log_y <- log(y1) + f * log_ratio + 0.5 * f * (1 - f) * delta * log_ratio
  } else if (abs(delta) < 0.5) {
    log_y <- log(y1) + log1p(f * expm1(delta)) / b
  } else {
    u <- log1p(-f); v <- log(f) + delta; m <- max(u, v)
    log_y <- log(y1) + (m + log(exp(u - m) + exp(v - m))) / b
  }
  min(y2, max(y1, .cstar_exp(log_y)))
}
length_weight <- function(length, coefficient, exponent) {
  .cstar_finite(length, coefficient, exponent)
  length <- as.double(length)
  coefficient <- as.double(coefficient)
  exponent <- as.double(exponent)
  .cstar_require(length >= 0 && coefficient > 0 && exponent > 0)
  if (length == 0) return(0)
  .cstar_exp(log(coefficient) + exponent * log(length))
}
weight_length <- function(weight, coefficient, exponent) {
  .cstar_finite(weight, coefficient, exponent)
  weight <- as.double(weight)
  coefficient <- as.double(coefficient)
  exponent <- as.double(exponent)
  .cstar_require(weight >= 0 && coefficient > 0 && exponent > 0)
  if (weight == 0) return(0)
  .cstar_exp((log(weight) - log(coefficient)) / exponent)
}
allometric_fecundity <- function(size, coefficient, exponent) length_weight(size, coefficient, exponent)
maturity_logistic <- function(x, x50, slope) {
  .cstar_finite(x, x50, slope)
  x <- as.double(x)
  x50 <- as.double(x50)
  slope <- as.double(slope)
  .cstar_require(slope > 0)
  .cstar_sigmoid(.cstar_scaled_difference(x, x50, slope))
}
maturity_logistic95 <- function(x, x50, x95) {
  .cstar_finite(x, x50, x95)
  x <- as.double(x)
  x50 <- as.double(x50)
  x95 <- as.double(x95)
  .cstar_require(x95 > x50)
  span <- .cstar_result(x95 - x50)
  .cstar_sigmoid(log(19) * .cstar_standardize(x, x50, span))
}
maturity_knife_edge <- function(x, threshold) {
  .cstar_finite(x, threshold)
  x <- as.double(x)
  threshold <- as.double(threshold)
  as.numeric(x >= threshold)
}
mortality_then_tmax <- function(tmax) {
  .cstar_finite(tmax)
  tmax <- as.double(tmax); .cstar_require(tmax > 0)
  .cstar_exp(log(4.899) - 0.916 * log(tmax))
}
mortality_then_growth <- function(k, linf_cm) {
  .cstar_finite(k, linf_cm)
  k <- as.double(k)
  linf_cm <- as.double(linf_cm); .cstar_require(k > 0 && linf_cm > 0)
  .cstar_exp(log(4.118) + 0.73 * log(k) - 0.33 * log(linf_cm))
}
survival <- function(mortality, dt) {
  .cstar_finite(mortality, dt)
  mortality <- as.double(mortality)
  dt <- as.double(dt); .cstar_require(mortality >= 0 && dt >= 0)
  exp(-mortality * dt)
}
mortality_from_survival <- function(probability, dt) {
  .cstar_finite(probability, dt)
  probability <- as.double(probability)
  dt <- as.double(dt); .cstar_require(probability > 0 && probability <= 1 && dt > 0)
  .cstar_result(-log(probability) / dt)
}
longevity_from_mortality <- function(mortality, remaining) {
  .cstar_finite(mortality, remaining)
  mortality <- as.double(mortality)
  remaining <- as.double(remaining); .cstar_require(mortality > 0 && remaining > 0 && remaining < 1)
  .cstar_result(-log(remaining) / mortality)
}
normal_length_probability <- function(lower, upper, mean, sd) {
  .cstar_finite(mean, sd)
  mean <- as.double(mean)
  sd <- as.double(sd); .cstar_bounds(lower, upper); .cstar_require(mean >= 0 && sd > 0)
  .cstar_normal_interval(.cstar_standardize(lower, mean, sd), .cstar_standardize(upper, mean, sd))
}
lognormal_length_probability <- function(lower, upper, mean, cv) {
  .cstar_finite(mean, cv)
  mean <- as.double(mean)
  cv <- as.double(cv); .cstar_bounds(lower, upper)
  .cstar_require(lower >= 0 && mean > 0 && cv > 0)
  variance <- if (cv <= 1) log1p(cv * cv) else 2 * log(cv) + log1p((1 / cv)^2)
  sdlog <- sqrt(variance); .cstar_require(sdlog > 0)
  mu <- log(mean) - variance / 2
  lo <- if (lower == 0) -Inf else (log(lower) - mu) / sdlog
  .cstar_normal_interval(lo, (log(upper) - mu) / sdlog)
}
age_length_key <- function(means, spreads, edges, distribution = "normal") {
  .cstar_require(is.numeric(means) && !is.complex(means) && is.numeric(spreads) &&
                   !is.complex(spreads) && is.numeric(edges) && !is.complex(edges))
  .cstar_require(length(means) > 0 && length(means) == length(spreads) && length(edges) >= 2)
  .cstar_require(length(distribution) == 1L && distribution %in% c("normal", "lognormal"))
  fn <- if (distribution == "normal") normal_length_probability else lognormal_length_probability
  result <- matrix(0, nrow = length(means), ncol = length(edges) - 1L)
  for (i in seq_along(means)) for (j in seq_len(length(edges) - 1L))
    result[i, j] <- fn(edges[j], edges[j + 1L], means[i], spreads[i])
  result
}
