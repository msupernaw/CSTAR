# Rscript examples/stochastic_recruitment.R from root.
# Supplied common innovations; recruitment enters at each next annual boundary.
for(file in c("growth","life_history","recruitment","selectivity","population","observations","estimation","stochastic_recruitment")) source(file.path("packages/R/R",paste0(file,".R")))
run_stochastic_projection <- function() {
 draws<-read.csv("examples/data/observation_draws.csv",colClasses="character");z<-as.numeric(draws$normal_z)
 baseline<-rep(constant_recruitment(500),length(z))
 ar<-stochastic_recruitment(baseline,z,.3,.6);independent<-stochastic_recruitment(baseline,z,.3)
 d<-recruitment_deviation_diagnostics(ar$path$deviations,.3,.6)
 stopifnot(all(abs(z-d$path$standardized_innovations)<1e-12))
 objective<-assemble_objective("recruitment_process",d$total_nll);stopifnot(is.finite(objective$total))
 ages<-1:6;initial<-c(1000,800,600,400,200,100)
 weights<-vapply(ages,function(a) length_weight(von_bertalanffy(80,.2,0,a),.01,3),numeric(1))
 maturity<-vapply(ages,function(a) maturity_logistic95(a,3,5),numeric(1))
 selection<-rbind(vapply(ages,function(a) selectivity_logistic95(a,2,4),numeric(1)),vapply(ages,function(a) selectivity_double_normal(a,4,1.5,2),numeric(1)))
 fishing<-fishing_mortality_at_age(c(.15,.1),selection)
 projection<-project_population(initial,rep(.2,6),fishing,weights,maturity,ar$recruitment,.25,.5)
 for(i in seq_along(projection$years)) {
  step<-projection$years[[i]]
  stopifnot(all(abs(step$survivors+step$natural_deaths+colSums(step$catch_numbers)-step$numbers_at_start)<1e-9+1e-12*step$numbers_at_start),
            abs(sum(step$numbers_next)+step$terminal_outflow-sum(step$survivors)-ar$recruitment[i])<1e-9,abs(step$numbers_next[1]-ar$recruitment[i])<1e-9)
 }
 list(ar=ar,independent=independent,diagnostics=d,objective=objective,projection=projection)
}
result<-run_stochastic_projection()
print(data.frame(boundary_year=seq_along(result$ar$recruitment),independent_recruits=result$independent$recruitment,ar1_recruits=result$ar$recruitment,ar1_log_variance=result$ar$path$marginal_variances,process_nll=result$diagnostics$nll_by_year))
print(result$objective)
