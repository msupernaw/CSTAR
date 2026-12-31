source("packages/R/R/growth.R")
fixture <- read.csv("tests/fixtures/von_bertalanffy.csv")
for (i in seq_len(nrow(fixture))) {
  row <- fixture[i, ]
  actual <- von_bertalanffy(row$linf, row$k, row$t0, row$age)
  stopifnot(is.finite(actual), abs(actual - row$expected) <= 1e-12 + 1e-12 * abs(row$expected))
}
invalid <- list(c(0,1,0,1), c(-1,1,0,1), c(100,-1,0,1), c(100,1,0,-1),
                c(Inf,1,0,1), c(100,NaN,0,1), list(c(1,2),1,0,1), list(TRUE,1,0,1))
for (values in invalid) {
  result <- try(do.call(von_bertalanffy, as.list(values)), silent = TRUE)
  stopifnot(inherits(result, "try-error"))
}
lengths <- vapply(0:99, function(age) von_bertalanffy(100,.2,0,age), numeric(1))
stopifnot(all(diff(lengths) >= 0), all(lengths >= 0 & lengths <= 100))
cat(nrow(fixture), "shared cases passed\n")
source("packages/R/tests/test_life_history.R")
source("packages/R/tests/test_recruitment.R")
source("packages/R/tests/test_selectivity.R")
source("packages/R/tests/test_population.R")
source("packages/R/tests/test_per_recruit.R")
source("packages/R/tests/test_catch_inversion.R")
source("packages/R/tests/test_observations.R")
source("packages/R/tests/test_overdispersion.R")
source("packages/R/tests/test_ageing_error.R")
source("packages/R/tests/test_estimation.R")
source("examples/estimation.R")
source("packages/R/tests/test_stochastic_recruitment.R")
source("examples/stochastic_recruitment.R")
source("packages/R/tests/test_fit_diagnostics.R")
source("packages/R/tests/test_uncertainty.R")
source("packages/R/tests/test_profiling.R")
source("packages/R/tests/test_box_gradient.R")
source("packages/R/tests/test_adaptive_profiling.R")
