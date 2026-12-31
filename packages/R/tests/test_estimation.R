source("packages/R/R/estimation.R")
x<-obs_rows("estimation_transforms.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];args<-list(as.numeric(r$value));if(r$lower!="~") args<-c(args,list(as.numeric(r$lower),as.numeric(r$upper)))
 fn<-function() do.call(r$routine,args)
 if(r$expected=="error") obs_error(fn) else obs_close(fn(),as.numeric(r$expected),1e-323)
}
x<-obs_rows("estimation_objectives.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];labels<-if(r$names=="~") character() else strsplit(r$names,"|",fixed=TRUE)[[1]]
 args<-list(labels,obs_vec(r$contributions));if(r$weights!="default") args<-c(args,list(obs_vec(r$weights)))
 fn<-function() do.call(assemble_objective,args)
 if(r$expected_total=="error") obs_error(fn) else {
  v<-fn();stopifnot(identical(v$names,labels));obs_close(v$contributions,args[[2]])
  obs_close(v$weights,if(length(args)==2) rep(1,length(labels)) else args[[3]])
  obs_close(v$weighted_contributions,obs_vec(r$expected_weighted),1e-323);obs_close(v$total,as.numeric(r$expected_total),1e-323)
 }
}
for(u in c(-5,-1,0,1,5)) {
 obs_close(inverse_positive_transform(positive_transform(u)),u)
 obs_close(inverse_bounded_transform(bounded_transform(u,-2,5),-2,5),u)
 h<-1e-5;d<-(bounded_transform(u+h,-2,5)-bounded_transform(u-h,-2,5))/(2*h)
 obs_close(log(d),bounded_log_jacobian(u,-2,5),1e-8)
 d<-(positive_transform(u+h)-positive_transform(u-h))/(2*h);obs_close(log(d),positive_log_jacobian(u),1e-8)
}
obs_close(inverse_bounded_transform(1-.Machine$double.eps/2,0,1),36.736800569677101,1e-12)
labels<-c("survey","ages");terms<-c(-2,5);weights<-c(1,.5)
v<-assemble_objective(labels,terms,weights);obs_close(v$total,.5);v$names[1]<-"changed";v$contributions[1]<-999;v$weights[1]<-999
stopifnot(identical(labels,c("survey","ages")),identical(terms,c(-2,5)),identical(weights,c(1,.5)))
for(bad in list(TRUE,numeric(),1i,"1",NULL)) {
 obs_error(function() positive_transform(bad));obs_error(function() bounded_transform(0,bad,1));obs_error(function() assemble_objective("a",bad))
}
cat("Estimation transform, Jacobian and objective references passed\n")
