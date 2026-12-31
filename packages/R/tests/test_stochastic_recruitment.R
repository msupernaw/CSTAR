source("packages/R/R/stochastic_recruitment.R")
sr_field<-function(v,key) {for(k in strsplit(key,".",fixed=TRUE)[[1]]) v<-v[[k]];v}
results<-list();x<-obs_rows("stochastic_recruitment_paths.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];args<-list(obs_vec(r$innovations),as.numeric(r$sigma),as.numeric(r$rho),r$initialization,as.numeric(r$initial));b<-obs_vec(r$baseline)
 if(r$expected=="error") {obs_error(function() do.call(recruitment_deviation_path,args));obs_error(function() do.call(stochastic_recruitment,c(list(b),args,list(r$parameterization))))} else {
  p<-do.call(recruitment_deviation_path,args);v<-do.call(stochastic_recruitment,c(list(b),args,list(r$parameterization)));stopifnot(identical(p,v$path));results[[r$case]]<-v
 }
}
x<-obs_rows("stochastic_recruitment_path_expected.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];v<-sr_field(results[[r$case]],r$field)
 if(r$field %in% c("parameterization","path.initialization")) stopifnot(v==r$expected) else obs_close(v,obs_vec(r$expected),if(r$field %in% c("recruitment","baseline","path.innovation_sds","path.marginal_variances")) 1e-323 else 1e-12)
}
results<-list();x<-obs_rows("stochastic_recruitment_nll.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];args<-list(obs_vec(r$deviations),as.numeric(r$sigma),as.numeric(r$rho),r$initialization,as.numeric(r$initial))
 if(r$expected=="error") {obs_error(function() do.call(recruitment_deviation_diagnostics,args));obs_error(function() do.call(recruitment_deviation_nll,args))} else {
  v<-do.call(recruitment_deviation_diagnostics,args);results[[r$case]]<-v;obs_close(v$total_nll,as.numeric(r$expected));obs_close(do.call(recruitment_deviation_nll,args),v$total_nll)
 }
}
x<-obs_rows("stochastic_recruitment_nll_expected.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];v<-sr_field(results[[r$case]],r$field)
 if(r$field=="path.initialization") stopifnot(v==r$expected) else obs_close(v,obs_vec(r$expected),if(r$field %in% c("path.innovation_sds","path.marginal_variances")) 1e-323 else 1e-10)
}
x<-obs_rows("stochastic_recruitment_scaling.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];args<-c(unname(lapply(r[c("baseline","deviations","means","variances")],obs_vec)),list(r$parameterization))
 if(r$expected=="error") obs_error(function() do.call(apply_recruitment_deviations,args)) else obs_close(do.call(apply_recruitment_deviations,args),obs_vec(r$expected),1e-323)
}
z<-c(1,-.5,0,2,-1);b<-rep(500,5);sigma<-.3
for(rho in c(0,.6,-.6)) for(mode in c("stationary","conditional")) {
 initial<-if(mode=="conditional") .7 else 0
 v<-stochastic_recruitment(b,z,sigma,rho,mode,initial);p<-v$path;d<-recruitment_deviation_diagnostics(p$deviations,sigma,rho,mode,initial)
 obs_close(d$path$standardized_innovations,z)
 obs_close(d$total_nll,sum(vapply(z,function(x) normal_nll(x,0,1),numeric(1)))+sum(log(p$innovation_sds)))
 median<-stochastic_recruitment(b,z,sigma,rho,mode,initial,"median")$recruitment
 obs_close(median,v$recruitment*exp(p$marginal_variances/2))
 obs_close(stochastic_recruitment(b*100,z,sigma,rho,mode,initial)$recruitment,v$recruitment*100)
}
obs_close(recruitment_deviation_path(z,sigma)$deviations,sigma*z)
stopifnot(identical(stochastic_recruitment(b,z,0,.6,"conditional",2)$recruitment,b))
obs_close(stochastic_recruitment(b,z,sigma,.6,"conditional",0)$recruitment,stochastic_recruitment(b,z,sigma,.6,"conditional",2)$recruitment)
v<-stochastic_recruitment(b,z,sigma);v$baseline[1]<-999;v$path$standardized_innovations[1]<-999;stopifnot(b[1]==500,z[1]==1,recruitment_deviation_path(1,1e-160)$deviations[1]>0)
obs_error(function() stochastic_recruitment(500,z,sigma))
for(bad in list(TRUE,numeric(),1i,"1",NULL)) {
 obs_error(function() recruitment_deviation_path(bad,.3));obs_error(function() recruitment_deviation_path(0,bad));obs_error(function() recruitment_deviation_diagnostics(bad,.3));obs_error(function() apply_recruitment_deviations(bad,0,0,0))
}
cat("Stochastic recruitment references, innovations, density constants and scaling checks passed\n")
