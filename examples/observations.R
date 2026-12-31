# Rscript examples/observations.R (from root); lengths cm, biomass grams.
for(file in c("growth","life_history","selectivity","population","observations")) source(file.path("packages/R/R",paste0(file,".R")))
ages<-1:6;numbers<-c(1000,800,600,400,200,100);natural<-rep(.2,6)
weights<-vapply(ages,function(a) length_weight(von_bertalanffy(80,.2,0,a),.01,3),numeric(1))
maturity<-vapply(ages,function(a) maturity_logistic95(a,3,5),numeric(1))
selectivity<-rbind(vapply(ages,function(a) selectivity_logistic95(a,2,4),numeric(1)),vapply(ages,function(a) selectivity_double_normal(a,4,1.5,2),numeric(1)))
fishing<-fishing_mortality_at_age(c(.15,.1),selectivity)
draws<-read.csv("examples/data/observation_draws.csv",colClasses="character")
cat("year,predicted_index,observed_lognormal,normal_nll,lognormal_nll,multinomial_nll\n")
for(i in seq_len(nrow(draws))) {
 row<-draws[i,];step<-annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
 survey<-survey_index(numbers,step$total_mortality,selectivity[1,],weights,.5,.01,"biomass")
 pred<-survey$expected_index;p<-age_composition(survey$vulnerable_numbers_at_age)
 zn<-as.numeric(row$normal_z);zl<-as.numeric(row$lognormal_z)
 on<-pred+.1*pred*zn;ol<-pred*exp(-.2^2/2+.2*zl)
 counts<-numeric(6);cdf<-cumsum(p);cdf[6]<-1
 for(u in as.numeric(strsplit(row$uniforms,"|",fixed=TRUE)[[1]])) {a<-which(u<cdf)[1];counts[a]<-counts[a]+1}
 scores<-c(normal_nll(on,pred,.1*pred),lognormal_nll(ol,pred,.2),multinomial_nll(counts,p))
 stopifnot(sum(counts)==200,all(is.finite(scores)),abs(normal_residual(on,pred,.1*pred)-zn)<1e-12,abs(lognormal_residual(ol,pred,.2)-zl)<1e-12,multinomial_residuals(counts,p)$sample_size==200)
 cat(paste(c(row$year,pred,ol,scores),collapse=","),"\n",sep="")
 numbers<-step$numbers_next
}
