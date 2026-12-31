source("packages/R/R/population.R")
pop_flat <- function(value) if (is.matrix(value)) as.double(t(value)) else as.double(value)
pop_close <- function(actual,expected,atol=1e-323) {
  actual <- pop_flat(actual);expected <- pop_flat(expected)
  stopifnot(length(actual) == length(expected),all(is.finite(actual)),all(actual >= 0),
            all(abs(actual-expected) <= atol+1e-12*abs(expected)))
}
pop_vec <- function(text) {
  if (is.na(text) || text %in% c("","~")) return(numeric())
  as.numeric(strsplit(gsub(";","|",text,fixed=TRUE),"|",fixed=TRUE)[[1L]])
}
pop_mat <- function(text,ages) {
  if (text == "~") return(matrix(numeric(),0,ages))
  do.call(rbind,lapply(strsplit(text,";",fixed=TRUE)[[1L]],pop_vec))
}
for (filename in c("population.csv","population_invalid.csv")) {
  fixture <- read.csv(file.path("tests/fixtures",filename),colClasses="character",na.strings="")
  for (i in seq_len(nrow(fixture))) {
    row <- fixture[i,]
    args <- as.list(as.numeric(unlist(row[paste0("arg",1:5)])))
    args <- args[!vapply(row[paste0("arg",1:5)],is.na,logical(1))]
    if (filename == "population_invalid.csv") stopifnot(inherits(try(do.call(row$routine,args),silent=TRUE),"try-error")) else
      pop_close(do.call(row$routine,args),as.numeric(row$expected))
  }
  cat(nrow(fixture),filename,"cases passed\n")
}
inputs <- read.csv("tests/fixtures/population_scenarios.csv",colClasses="character")
projections <- list()
for (i in seq_len(nrow(inputs))) {
  row <- inputs[i,];n <- pop_vec(row$numbers);m <- pop_vec(row$natural);f <- pop_mat(row$fishing,length(n))
  w <- pop_vec(row$weights);mat <- pop_vec(row$maturity);r <- pop_vec(row$recruitments)
  result <- project_population(n,m,f,w,mat,r,as.numeric(row$spawn_time),as.numeric(row$female_fraction),row$plus_group == "1")
  projections[[row$case]] <- result
  stopifnot(identical(dim(result$numbers),c(length(r)+1L,length(n))))
  for (y in seq_along(result$years)) {
    step <- result$years[[y]]
    stopifnot(identical(dim(step$catch_numbers),c(nrow(f),length(n))),identical(dim(step$catch_biomass),c(nrow(f),length(n))))
    pop_close(step$survivors+step$natural_deaths+colSums(step$catch_numbers),step$numbers_at_start,1e-12)
    pop_close(sum(step$numbers_next)+step$terminal_outflow,sum(step$survivors)+r[y],1e-12)
    combined <- sum(vapply(seq_along(n),function(a) baranov_catch_numbers(step$numbers_at_start[a],sum(f[,a]),step$total_mortality[a],1),numeric(1)))
    pop_close(step$total_catch_numbers,combined,1e-12)
    pop_close(step$total_catch_biomass,sum(sweep(step$catch_numbers,2,w,"*")),1e-12)
  }
  stopifnot(identical(n,pop_vec(row$numbers)))
}
expected <- read.csv("tests/fixtures/population_expected.csv",colClasses="character")
for (i in seq_len(nrow(expected))) {
  row <- expected[i,];result <- projections[[row$case]];year <- as.integer(row$year)
  actual <- if (year == -1L) result$numbers else result$years[[year+1L]][[row$field]]
  pop_close(actual,pop_vec(row$expected))
}
cat(nrow(expected),"projection output checks passed\n")
for (n in c(0,100,1e6)) for (m in c(0,.2,1)) for (f in list(numeric(),c(0,0),c(.1,.2))) for (dt in c(0,.1,1,5)) {
  part <- mortality_partition(n,m,f,dt)
  pop_close(part$survivors+part$natural_deaths+sum(part$fleet_catch_numbers),n,1e-12)
  pop_close(sum(part$fleet_catch_numbers),baranov_catch_numbers(n,sum(f),part$total_mortality,dt),1e-12)
}
pop_close(fishing_mortality_at_age(c(.1,.2),matrix(c(1,0,2,0,1,2),2,byrow=TRUE)),matrix(c(.1,0,.2,0,.2,.4),2,byrow=TRUE))
stopifnot(identical(dim(fishing_mortality_at_age(numeric(),matrix(numeric(),0,2))),c(0L,2L)))
pop_close(baranov_catch_numbers(100,.2,.5,1),baranov_catch_numbers(100,.1,.25,2))
pop_close(advance_numbers_at_age(80,log(2),10),50)
pop_close(advance_numbers_at_age(80,log(2),10,FALSE),10)
pop_close(population_biomass(c(100,50),c(1,2)),200)
pop_close(spawning_biomass(c(100,50),c(1,2),c(.5,1),c(0,0),0,.5),75)
pop_close(spawning_biomass(c(100,50),c(1,2),c(.5,1),c(.2,.4),1),population_biomass(c(survivors_at_time(100,.2,1),survivors_at_time(50,.4,1)),c(.5,2)))
invalid <- list(function() total_mortality(-1,numeric()),function() total_mortality(0,-1),
  function() total_mortality(1e308,1e308),function() total_mortality(0,NaN),
  function() mortality_partition(-1,0,numeric(),1),function() mortality_partition(1,0,Inf,0),
  function() fishing_mortality_at_age(1,matrix(numeric(),0,2)),function() fishing_mortality_at_age(1,matrix(0,1,0)),
  function() fishing_mortality_at_age(1,matrix(-1,1,1)),function() fishing_mortality_at_age(1e308,matrix(1e308,1,1)),
  function() advance_numbers_at_age(numeric(),numeric(),0),function() advance_numbers_at_age(1,c(0,0),0),
  function() advance_numbers_at_age(1,0,-1),function() advance_numbers_at_age(1,0,0,1),function() advance_numbers_at_age(1e308,0,1e308),
  function() population_biomass(1,numeric()),function() population_biomass(1e308,1e308),
  function() spawning_biomass(1,1,2,0,0),function() spawning_biomass(1,1,1,0,1.1),
  function() spawning_biomass(1,1,1,0,0,1.1),function() spawning_biomass(1,1,1,-1,0,0),
  function() annual_population_step(1,0,matrix(c(0,0),1),1,1,0),function() annual_population_step(1,0,matrix(numeric(),0,1),1,2,0),
  function() annual_population_step(1,0,matrix(numeric(),0,1),1,1,0,0,1,1),
  function() project_population(1,0,matrix(numeric(),0,1),1,1,numeric()),
  function() project_population(1,0,matrix(numeric(),0,1),1,1,c(0,-1)))
for (fn in invalid) stopifnot(inherits(try(fn(),silent=TRUE),"try-error"))
for (value in list(TRUE,numeric(),1i,"1")) stopifnot(inherits(try(survivors_at_time(value,0,1),silent=TRUE),"try-error"))
n <- c(100,50);f <- matrix(c(.1,.2),1)
result <- project_population(n,c(.1,.1),f,c(1,2),c(0,1),c(10,10))
stopifnot(identical(n,c(100,50)),identical(f,matrix(c(.1,.2),1)))
value <- result$numbers[2,1];result$years[[1]]$numbers_next[1] <- 999
stopifnot(result$numbers[2,1] == value,result$years[[2]]$numbers_at_start[1] == value)
pop_close(baranov_catch_numbers(2000000000L,1L,2L,1L),1e9*(1-exp(-2)))
