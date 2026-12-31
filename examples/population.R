# Rscript examples/population.R; source from root or use library(cstar).
# Ages 1..6 with terminal 6+; lengths cm, weights grams, annual rates.
for (file in c("growth","life_history","recruitment","selectivity","population"))
  source(file.path("packages/R/R",paste0(file,".R")))
ages <- 1:6
weights <- vapply(ages,function(a) length_weight(von_bertalanffy(80,.2,0,a),.01,3),numeric(1))
maturity <- vapply(ages,function(a) maturity_logistic95(a,3,5),numeric(1))
selectivity <- rbind(vapply(ages,function(a) selectivity_logistic95(a,2,4),numeric(1)),
                     vapply(ages,function(a) selectivity_double_normal(a,4,1.5,2),numeric(1)))
fishing <- fishing_mortality_at_age(c(.15,.1),selectivity)
initial <- c(1000,800,600,400,200,100)
recruitments <- rep(constant_recruitment(500),5)
result <- project_population(initial,rep(.2,6),fishing,weights,maturity,recruitments,.25,.5)
for (y in seq_along(result$years)) {
  step <- result$years[[y]]
  print(c(year=y-1L,biomass_start_g=step$biomass_start,spawning_biomass_g=step$spawning_biomass,
          catch_numbers=step$total_catch_numbers,catch_biomass_g=step$total_catch_biomass))
  accounted <- step$survivors+step$natural_deaths+colSums(step$catch_numbers)
  stopifnot(all(abs(accounted-step$numbers_at_start) < 1e-9+1e-12*step$numbers_at_start),
            abs(sum(step$numbers_next)+step$terminal_outflow-sum(step$survivors)-recruitments[y]) < 1e-9)
}
stopifnot(nrow(result$numbers) == 6L,identical(initial,c(1000,800,600,400,200,100)))
