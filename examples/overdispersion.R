# Rscript examples/overdispersion.R (from root); lengths cm, biomass grams.
for(file in c("growth","life_history","selectivity","population","observations","overdispersion")) source(file.path("packages/R/R",paste0(file,".R")))
ages<-1:6;numbers<-c(1000,800,600,400,200,100);natural<-rep(.2,6)
weights<-vapply(ages,function(a) length_weight(von_bertalanffy(80,.2,0,a),.01,3),numeric(1))
maturity<-vapply(ages,function(a) maturity_logistic95(a,3,5),numeric(1))
selectivity<-rbind(vapply(ages,function(a) selectivity_logistic95(a,2,4),numeric(1)),vapply(ages,function(a) selectivity_double_normal(a,4,1.5,2),numeric(1)))
fishing<-fishing_mortality_at_age(c(.15,.1),selectivity)
draws<-read.csv("examples/data/observation_draws.csv",colClasses="character")
theta<-10
cat("year,dm_nll,multinomial_nll,effective_sample_size,variance_inflation\n")
for(i in seq_len(nrow(draws))) {
 row<-draws[i,];step<-annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
 survey<-survey_index(numbers,step$total_mortality,selectivity[1,],weights,.5,.01,"biomass")
 p<-age_composition(survey$vulnerable_numbers_at_age);counts<-numeric(6);j<-0
 # Polya urn reinforcement gives a DM(theta*p) composition.
 for(u in as.numeric(strsplit(row$uniforms,"|",fixed=TRUE)[[1]])) {
  cdf<-cumsum((theta*p+counts)/(theta+j));cdf[6]<-1
  a<-which(u<cdf)[1];counts[a]<-counts[a]+1;j<-j+1
 }
 nll<-dirichlet_multinomial_nll(counts,p,theta);d<-dirichlet_multinomial_residuals(counts,p,theta)
 stopifnot(sum(counts)==200,is.finite(nll),abs(d$effective_sample_size-200*11/210)<1e-12,all(is.finite(d$standardized_residuals)))
 cat(paste(c(row$year,nll,multinomial_nll(counts,p),d$effective_sample_size,d$variance_inflation),collapse=","),"\n",sep="")
 numbers<-step$numbers_next
}
