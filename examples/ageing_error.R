# Rscript examples/ageing_error.R (from root); lengths cm, biomass grams.
for(file in c("growth","life_history","selectivity","population","observations","overdispersion","ageing_error")) source(file.path("packages/R/R",paste0(file,".R")))
ages<-1:6;numbers<-c(1000,800,600,400,200,100);natural<-rep(.2,6)
weights<-vapply(ages,function(a) length_weight(von_bertalanffy(80,.2,0,a),.01,3),numeric(1))
maturity<-vapply(ages,function(a) maturity_logistic95(a,3,5),numeric(1))
selectivity<-rbind(vapply(ages,function(a) selectivity_logistic95(a,2,4),numeric(1)),vapply(ages,function(a) selectivity_double_normal(a,4,1.5,2),numeric(1)))
fishing<-fishing_mortality_at_age(c(.15,.1),selectivity)
draws<-read.csv("examples/data/observation_draws.csv",colClasses="character")
error<-ageing_error_normal(ages-.15,.35+.07*ages,c(-Inf,1.5,2.5,3.5,4.5,5.5,Inf))
# Assigned ages 1..6 -> bins 1,2,3,4+.
aggregation<-rbind(c(1,0,0,0),c(0,1,0,0),c(0,0,1,0),c(0,0,0,1),c(0,0,0,1),c(0,0,0,1))
combined<-compose_ageing_error(error,aggregation)
cat("year,predicted_4plus,observed_4plus,multinomial_nll,dm_nll_observed_scale\n")
for(i in seq_len(nrow(draws))) {
 row<-draws[i,];step<-annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
 survey<-survey_index(numbers,step$total_mortality,selectivity[1,],weights,.5,.01,"biomass")
 vulnerable<-survey$vulnerable_numbers_at_age;p<-observed_age_composition(vulnerable,combined)
 mapped<-apply_ageing_error(vulnerable,combined);sequential<-apply_ageing_error(apply_ageing_error(vulnerable,error),aggregation)
 stopifnot(abs(sum(mapped)-sum(vulnerable))<1e-8,all(abs(mapped-sequential)<1e-9))
 counts<-numeric(4);cdf<-cumsum(p);cdf[4]<-1
 for(u in as.numeric(strsplit(row$uniforms,"|",fixed=TRUE)[[1]])) {a<-which(u<cdf)[1];counts[a]<-counts[a]+1}
 score<-multinomial_nll(counts,p)
 # Alternative DM model defined on observed bins, not the push-forward of a latent DM.
 dm<-dirichlet_multinomial_nll(counts,p,10)
 stopifnot(sum(counts)==200,is.finite(score),is.finite(dm))
 cat(paste(c(row$year,p[4],counts[4]/200,score,dm),collapse=","),"\n",sep="")
 numbers<-step$numbers_next
}
