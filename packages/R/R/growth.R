# Length at age under scientific specification 0.2.0.
von_bertalanffy <- function(linf, k, t0, age) {
  values <- list(linf, k, t0, age)
  valid <- vapply(values, function(x) is.numeric(x) && !is.complex(x) &&
                    length(x) == 1L && is.finite(x), logical(1))
  if (!all(valid) || linf <= 0 || k < 0 || age < t0)
    stop("Expected finite real scalars, linf > 0, k >= 0 and age >= t0")
  linf <- as.double(linf); k <- as.double(k); t0 <- as.double(t0); age <- as.double(age)
  if (k == 0) return(0)
  difference <- age - t0
  elapsed <- if (is.finite(difference)) k * difference else k * age - k * t0
  linf * -expm1(-elapsed)
}
