# Rscript examples/catch_inversion.R; single-year known-rate recovery, weights grams.
for (name in c("growth","life_history","selectivity","population","catch_inversion"))
  source(file.path("packages/R/R",paste0(name,".R")))
ages <- 1:6;numbers <- c(1000,800,600,400,200,100);natural <- rep(.2,6)
weights <- vapply(ages,function(a) length_weight(von_bertalanffy(80,.2,0,a),.01,3),numeric(1))
maturity <- vapply(ages,function(a) maturity_logistic95(a,3,5),numeric(1))
selectivity <- rbind(vapply(ages,function(a) selectivity_logistic95(a,2,4),numeric(1)),
                     vapply(ages,function(a) selectivity_double_normal(a,4,1.5,2),numeric(1)))
shares <- c(.6,.4);known_level <- .35
forward <- catch_at_fishing_level(numbers,natural,selectivity,shares,weights,known_level)
answer <- solve_catch_target(numbers,natural,selectivity,shares,weights,forward$total_catch_biomass,"biomass",0,2)
print(answer)
stopifnot(answer$converged,abs(answer$fishing_level-known_level) <= 2e-8)
recovered <- catch_at_fishing_level(numbers,natural,selectivity,shares,weights,answer$fishing_level)
year <- annual_population_step(numbers,natural,recovered$fishing_mortality,weights,maturity,500,.25,.5)
stopifnot(abs(year$total_catch_biomass-forward$total_catch_biomass) <= answer$residual_tolerance+1e-8)
print(year$numbers_next)
impossible <- solve_catch_target(100,.2,matrix(1,1,1),1,2,101)
stopifnot(impossible$status == "target_above_limit",!impossible$converged)
