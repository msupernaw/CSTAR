source("packages/R/R/growth.R")
source("packages/R/R/life_history.R")
for (filename in c("life_history.csv", "life_history_invalid.csv")) {
  fixture <- read.csv(file.path("tests/fixtures", filename), colClasses = "character", na.strings = "")
  for (i in seq_len(nrow(fixture))) {
    row <- fixture[i, ]
    args <- as.list(as.numeric(unlist(row[paste0("arg", 1:7)])))
    args <- args[!vapply(row[paste0("arg", 1:7)], is.na, logical(1))]
    if (filename == "life_history_invalid.csv") {
      stopifnot(inherits(try(do.call(row$routine, args), silent = TRUE), "try-error"))
    } else {
      actual <- do.call(row$routine, args)
      expected <- as.numeric(row$expected)
      atol <- if (grepl("_length_probability$", row$routine)) 1e-300 else 1e-12
      if (!is.finite(actual) || abs(actual - expected) > atol + 1e-12 * abs(expected))
        stop(paste("Fixture failed:", row$routine, "row", i, "got", actual, "expected", expected))
    }
  }
  cat(nrow(fixture), filename, "cases passed\n")
}
for (age in c(0, .01, 1, 5, 20)) {
  size <- von_bertalanffy(100,.2,0,age)
  stopifnot(abs(von_bertalanffy_age(100,.2,0,size)-age) < 1e-10,
            abs(von_bertalanffy_update(100,.2,size,1)-von_bertalanffy(100,.2,0,age+1)) < 1e-10,
            abs(weight_length(length_weight(size,.01,3),.01,3)-size) < 1e-10,
            abs(mortality_from_survival(survival(.2,age+1),age+1)-.2) < 1e-12)
}
for (age in c(-10,0,10)) {
  stopifnot(abs(richards_growth(100,.2,0,1,age)-logistic_growth(100,.2,0,age)) < 1e-10,
            abs(richards_growth(100,.2,0,1e-9,age)-gompertz_growth(100,.2,0,age)) < 1e-6)
}
for (b in c(-2,0,1e-12,2)) {
  sizes <- vapply(0:10, function(t) schnute_growth(10,20,0,10,.2,b,t), numeric(1))
  stopifnot(all(diff(sizes) >= 0), all(sizes >= 10 & sizes <= 20))
}
key <- age_length_key(c(10,20),c(1,2),c(-Inf,10,20,Inf))
stopifnot(identical(dim(key),c(2L,3L)), all(abs(rowSums(key)-1) < 1e-12), all(key >= 0 & key <= 1))
key <- age_length_key(c(10,20),c(.2,.5),c(0,10,20,Inf),"lognormal")
stopifnot(all(abs(rowSums(key)-1) < 1e-12), sum(age_length_key(10,1,c(10,11))) < .5)
invalid <- list(list(numeric(),numeric(),c(0,1)),list(10,c(1,2),c(0,1)),list(10,0,c(0,1)),
                list(10,1,c(0,2,1)),list(10,1,c(0,0)),list(10,1,c(0,1),"bad"),list(10,1,c(-1,1),"lognormal"))
for (args in invalid) stopifnot(inherits(try(do.call(age_length_key,args), silent = TRUE),"try-error"))
for (value in list(TRUE, numeric(), "1", 1+1i))
  stopifnot(inherits(try(length_weight(value,1,3),silent=TRUE),"try-error"))
eggs <- vapply(0:10, function(age) allometric_fecundity(von_bertalanffy(100,.2,0,age),2,3)*maturity_logistic95(age,3,6), numeric(1))
stopifnot(eggs[1] == 0, all(diff(eggs) >= 0))
# Integer inputs obey the same double-precision contract without integer overflow.
stopifnot(survival(2000000000L, 2000000000L) == 0,
          is.finite(von_bertalanffy(100L, 1e-9, -2000000000L, 2000000000L)))

stopifnot(von_bertalanffy_rate(100L, 1L, -2000000000L, 2000000000L) == 0)
