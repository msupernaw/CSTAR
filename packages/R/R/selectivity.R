# Native selectivity shapes and grid operations; see specs/selectivity.md.
.sel_check <- function(condition) {
  if (!isTRUE(condition)) stop("Input outside the selectivity domain")
}
.sel_inputs <- function(...) {
  values <- list(...)
  valid <- vapply(values, function(x) is.numeric(x) && !is.complex(x) &&
                    length(x) == 1L && is.finite(x), logical(1))
  .sel_check(all(valid))
  vapply(values, as.double, numeric(1))
}
.sel_vector <- function(values) {
  .sel_check(is.numeric(values) && !is.complex(values) && is.null(dim(values)) &&
               length(values) > 0 && all(is.finite(values)))
  as.double(values)
}
.sel_scaled_difference <- function(x, center, scale) {
  difference <- x - center
  if (is.finite(difference)) scale * difference else scale * x - scale * center
}
.sel_standardize <- function(x, center, width) {
  difference <- x - center
  if (is.finite(difference)) difference / width else x / width - center / width
}
.sel_sigmoid <- function(z) {
  if (z >= 0) return(1 / (1 + exp(-z)))
  value <- exp(z)
  value / (1 + value)
}
selectivity_logistic <- function(x, x50, slope) {
  v <- .sel_inputs(x, x50, slope)
  x <- v[1L]; x50 <- v[2L]; slope <- v[3L]
  .sel_check(slope > 0)
  .sel_sigmoid(.sel_scaled_difference(x, x50, slope))
}
selectivity_logistic95 <- function(x, x50, x95) {
  v <- .sel_inputs(x, x50, x95)
  x <- v[1L]; x50 <- v[2L]; x95 <- v[3L]
  .sel_check(x95 > x50)
  span <- x95 - x50
  ratio <- if (is.finite(span)) .sel_standardize(x, x50, span) else (x / 2 - x50 / 2) / (x95 / 2 - x50 / 2)
  .sel_sigmoid(log(19) * ratio)
}
selectivity_double_logistic <- function(x, ascending50, ascending_slope, descending50, descending_slope) {
  v <- .sel_inputs(x, ascending50, ascending_slope, descending50, descending_slope)
  x <- v[1L]; ascending50 <- v[2L]; ascending_slope <- v[3L]
  descending50 <- v[4L]; descending_slope <- v[5L]
  .sel_check(ascending50 <= descending50 && ascending_slope > 0 && descending_slope > 0)
  .sel_sigmoid(.sel_scaled_difference(x, ascending50, ascending_slope)) *
    .sel_sigmoid(.sel_scaled_difference(descending50, x, descending_slope))
}
selectivity_normal <- function(x, peak, sd) {
  v <- .sel_inputs(x, peak, sd)
  x <- v[1L]; peak <- v[2L]; sd <- v[3L]
  .sel_check(sd > 0)
  z <- .sel_standardize(x, peak, sd)
  exp(-0.5 * z * z)
}
selectivity_double_normal <- function(x, peak, left_sd, right_sd) {
  v <- .sel_inputs(x, peak, left_sd, right_sd)
  x <- v[1L]; peak <- v[2L]; left_sd <- v[3L]; right_sd <- v[4L]
  .sel_check(left_sd > 0 && right_sd > 0)
  selectivity_normal(x, peak, if (x < peak) left_sd else right_sd)
}
selectivity_tabulated <- function(x, knots, values, extrapolation = "constant") {
  x <- .sel_inputs(x)[1L]
  knots <- .sel_vector(knots); values <- .sel_vector(values)
  .sel_check(length(knots) >= 2L && length(knots) == length(values))
  .sel_check(all(knots[-1L] > knots[-length(knots)]) && all(values >= 0))
  .sel_check(is.character(extrapolation) && length(extrapolation) == 1L &&
               !is.na(extrapolation) && extrapolation %in% c("constant", "zero", "error"))
  n <- length(knots)
  if (x < knots[1L] || x > knots[n]) {
    .sel_check(extrapolation != "error")
    if (extrapolation == "zero") return(0)
    return(if (x < knots[1L]) values[1L] else values[n])
  }
  i <- findInterval(x, knots)
  if (x == knots[i]) return(values[i])
  lo <- knots[i]; hi <- knots[i + 1L]; span <- hi - lo
  fraction <- if (is.finite(span)) (x - lo) / span else (x / 2 - lo / 2) / (hi / 2 - lo / 2)
  left <- values[i]; right <- values[i + 1L]
  result <- if (left <= right) left + fraction * (right - left) else right + (1 - fraction) * (left - right)
  min(max(left, right), max(min(left, right), result))
}
normalize_selectivity <- function(values) {
  values <- .sel_vector(values)
  .sel_check(all(values >= 0))
  maximum <- max(values)
  .sel_check(maximum > 0)
  values / maximum
}
selectivity_on_grid <- function(grid, evaluator, normalize = FALSE) {
  grid <- .sel_vector(grid)
  .sel_check(is.function(evaluator) && is.logical(normalize) && length(normalize) == 1L && !is.na(normalize))
  values <- vapply(grid, function(x) .sel_inputs(evaluator(x))[1L], numeric(1))
  .sel_check(all(values >= 0))
  if (normalize) normalize_selectivity(values) else values
}
