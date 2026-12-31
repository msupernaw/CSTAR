source("packages/R/R/selectivity.R")
source("packages/R/R/life_history.R")
sel_close <- function(actual,expected) {
  stopifnot(length(actual) == length(expected),all(is.finite(actual)),all(actual >= 0),
            all(abs(actual-expected) <= 1e-323+1e-12*abs(expected)))
}
sel_vector <- function(text) if (is.na(text) || text == "") numeric() else as.numeric(strsplit(text,"|",fixed=TRUE)[[1L]])
for (filename in c("selectivity.csv","selectivity_invalid.csv")) {
  fixture <- read.csv(file.path("tests/fixtures",filename),colClasses="character",na.strings="")
  for (i in seq_len(nrow(fixture))) {
    row <- fixture[i,]
    args <- as.list(as.numeric(unlist(row[paste0("arg",1:5)])))
    args <- args[!vapply(row[paste0("arg",1:5)],is.na,logical(1))]
    if (filename == "selectivity_invalid.csv") {
      stopifnot(inherits(try(do.call(row$routine,args),silent=TRUE),"try-error"))
    } else {
      actual <- do.call(row$routine,args)
      sel_close(actual,as.numeric(row$expected));stopifnot(actual <= 1)
    }
  }
  cat(nrow(fixture),filename,"cases passed\n")
}
fixture <- read.csv("tests/fixtures/selectivity_vectors.csv",colClasses="character",na.strings="")
for (i in seq_len(nrow(fixture))) {
  row <- fixture[i,]
  values <- sel_vector(row$values)
  fn <- if (row$routine == "normalize_selectivity") function() normalize_selectivity(values) else
    function() selectivity_tabulated(as.numeric(row$x),sel_vector(row$knots),values,row$extrapolation)
  if (row$expected == "error") stopifnot(inherits(try(fn(),silent=TRUE),"try-error")) else sel_close(fn(),sel_vector(row$expected))
}
cat(nrow(fixture),"selectivity vector cases passed\n")
ascending <- vapply(-10:20,function(x) selectivity_logistic(x,5,.7),numeric(1))
stopifnot(all(diff(ascending) >= 0))
for (x in -10:20) {
  sel_close(selectivity_logistic(x,5,.7),maturity_logistic(x,5,.7))
  sel_close(selectivity_logistic95(x,5,10),selectivity_logistic(x,5,log(19)/5))
  sel_close(selectivity_normal(x,5,2),selectivity_double_normal(x,5,2,2))
  sel_close(selectivity_normal(5-x,5,2),selectivity_normal(5+x,5,2))
  sel_close(selectivity_double_logistic(x,-2,1,2,1),selectivity_double_logistic(-x,-2,1,2,1))
}
sel_close(selectivity_normal(5,5,2),1)
sel_close(selectivity_double_normal(5,5,1,3),1)
sel_close(selectivity_double_normal(4,5,1,3),selectivity_double_normal(8,5,1,3))
sel_close(selectivity_logistic95(10,5,10),.95)
stopifnot(selectivity_double_logistic(40,0,1,0,1) > 0)
grid <- c(4,0,2,2,-1)
curve <- function(x) selectivity_double_logistic(x,0,1,4,1)
raw <- selectivity_on_grid(grid,curve)
sel_close(raw,vapply(grid,curve,numeric(1)));stopifnot(max(raw) < 1)
scaled <- selectivity_on_grid(grid,curve,TRUE)
sel_close(scaled,raw/max(raw));stopifnot(max(scaled) == 1,identical(grid,c(4,0,2,2,-1)))
sel_close(selectivity_on_grid(c(0,1),function(x) 0),c(0,0))
sel_close(normalize_selectivity(c(2,4,1)),c(.5,1,.25))
stopifnot(selectivity_on_grid(c(1,2),function(x) selectivity_normal(x,0,1),TRUE)[1L] == 1)
invalid <- list(list(numeric(),curve,FALSE),list(NaN,curve,FALSE),list(0,NULL,FALSE),
                list(0,function(x) -1,FALSE),list(0,function(x) NaN,FALSE),list(0,function(x) Inf,FALSE),
                list(0,function(x) TRUE,FALSE),list(0,function(x) c(1,2),FALSE),list(0,function(x) 0,TRUE),list(0,curve,1))
for (args in invalid) stopifnot(inherits(try(do.call(selectivity_on_grid,args),silent=TRUE),"try-error"))
for (value in list(TRUE,numeric(),1+1i,"1"))
  stopifnot(inherits(try(selectivity_normal(value,0,1),silent=TRUE),"try-error"))
knots <- c(0,1,2);values <- c(2,4,0)
for (i in seq_along(knots)) sel_close(selectivity_tabulated(knots[i],knots,values),values[i])
stopifnot(selectivity_tabulated(0,knots,values,"zero") == 2,selectivity_tabulated(-1,knots,values,"zero") == 0)
for (x in c(-1,0,.25,1,1.75,2,3)) {
  sel_close(selectivity_tabulated(x,knots,values),selectivity_tabulated(x*10,c(0,10,20),values))
  sel_close(selectivity_logistic(x,1,2),selectivity_logistic(x*10,10,.2))
  sel_close(selectivity_normal(x,1,2),selectivity_normal(x*10,10,20))
}
stopifnot(identical(knots,c(0,1,2)),identical(values,c(2,4,0)))
for (bad in list(c(TRUE,FALSE),list(0,1),c("0","1"),matrix(0,2,1))) {
  stopifnot(inherits(try(selectivity_tabulated(0,bad,c(0,1)),silent=TRUE),"try-error"),
            inherits(try(normalize_selectivity(bad),silent=TRUE),"try-error"))
}
# Integer coordinates are promoted before arithmetic.
sel_close(selectivity_normal(-2000000000L,2000000000L,2000000000L),exp(-2))
