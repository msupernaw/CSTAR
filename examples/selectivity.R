# Rscript examples/selectivity.R; use library(cstar) for an installed package.
source("packages/R/R/selectivity.R")
grid <- 0:10
curve <- function(x) selectivity_double_logistic(x,3,1,7,1)
raw <- selectivity_on_grid(grid,curve)
scaled <- selectivity_on_grid(grid,curve,normalize=TRUE)
print(data.frame(coordinate=grid,raw_double_logistic=raw,grid_normalized=scaled))
stopifnot(max(raw) < 1,max(scaled) == 1)
table <- function(x) selectivity_tabulated(x,c(0,5,10),c(0,2,1),"zero")
stopifnot(table(5) == 2,table(11) == 0,max(selectivity_on_grid(grid,table,TRUE)) == 1)
