# Rscript examples/estimation.R from root. Noiseless recovery, not a general optimizer API.
for(file in c("growth","life_history","selectivity","population","observations","ageing_error","estimation")) source(file.path("packages/R/R",paste0(file,".R")))
estimation_golden <- function(f,lo,hi) {
 ratio<-(sqrt(5)-1)/2;c<-hi-ratio*(hi-lo);d<-lo+ratio*(hi-lo);fc<-f(c);fd<-f(d)
 for(i in seq_len(64L)) {
  if(fc<fd) {hi<-d;d<-c;fd<-fc;c<-hi-ratio*(hi-lo);fc<-f(c)} else {lo<-c;c<-d;fc<-fd;d<-lo+ratio*(hi-lo);fd<-f(d)}
 }
 (lo+hi)/2
}
run_estimation_example <- function() {
 row<-read.csv("tests/fixtures/estimation_recovery.csv");counts<-c(row$count_1,row$count_2);evaluations<-0L
 objective<-function(uq,um) {
  evaluations<<-evaluations+1L;q<-positive_transform(uq);midpoint<-bounded_transform(um,.5,5.5)
  selection<-vapply(c(2,4),function(a) selectivity_logistic(a,midpoint,log(3)),numeric(1))
  survey<-survey_index(c(100,100),c(.2,.2),selection,c(1,1),.5,q)
  p<-observed_age_composition(survey$vulnerable_numbers_at_age,rbind(c(.9,.1),c(.1,.9)))
  # MLE reparameterization: no parameter-transform Jacobian is added.
  assemble_objective(c("survey_index","age_composition"),c(normal_nll(row$observed_index,survey$expected_index,row$sd),multinomial_nll(counts,p)))
 }
 fit_q<-function(um) estimation_golden(function(uq) objective(uq,um)$total,log(.001),log(.2))
 um<-estimation_golden(function(u) objective(fit_q(u),u)$total,-4,4);uq<-fit_q(um)
 q<-positive_transform(uq);midpoint<-bounded_transform(um,.5,5.5);answer<-objective(uq,um)
 known<-objective(inverse_positive_transform(row$catchability),inverse_bounded_transform(row$midpoint,.5,5.5))
 stopifnot(abs(q-row$catchability)<1e-7,abs(midpoint-row$midpoint)<1e-5,abs(answer$total-known$total)<1e-9,
           objective(uq+.1,um)$total>answer$total,objective(uq,um+.1)$total>answer$total)
 list(catchability=q,midpoint=midpoint,evaluations=evaluations,objective=answer)
}
print(run_estimation_example())
