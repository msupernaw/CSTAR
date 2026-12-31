source("packages/R/R/ageing_error.R")
ae_mat <- function(x) if(x %in% c("","~")) matrix(numeric(),0,0) else do.call(rbind,lapply(strsplit(x,";",fixed=TRUE)[[1]],obs_vec))
ae_flat <- function(x) if(is.matrix(x)) as.vector(t(x)) else x
x <- obs_rows("ageing_error.csv")
for(i in seq_len(nrow(x))) {
 r<-x[i,];routine<-r$routine
 args<-switch(routine,ageing_error_normal=lapply(r[c("means","sds","edges")],obs_vec),validate_ageing_error=list(ae_mat(r$first)),compose_ageing_error=list(ae_mat(r$first),ae_mat(r$second)),list(obs_vec(r$values),ae_mat(r$first)))
 args<-unname(args);fn<-function() do.call(routine,args)
 if(r$expected=="error") obs_error(fn) else {
  v<-fn();obs_close(ae_flat(v),obs_vec(gsub(";","|",r$expected,fixed=TRUE)),1e-323)
  if(is.matrix(v)) stopifnot(all(v>=0 & v<=1),all(abs(rowSums(v)-1)<1e-12))
 }
}
e<-rbind(c(.8,.2,0),c(.1,.8,.1),c(0,.3,.7));b<-rbind(c(1,0),c(1,0),c(0,1));c<-rbind(c(.7,.3),c(.2,.8));n<-c(100,50,20)
obs_close(apply_ageing_error(n,e),c(85,66,19));obs_close(sum(apply_ageing_error(n,e)),sum(n))
obs_close(apply_ageing_error(n,compose_ageing_error(e,b)),apply_ageing_error(apply_ageing_error(n,e),b))
obs_close(ae_flat(compose_ageing_error(compose_ageing_error(e,b),c)),ae_flat(compose_ageing_error(e,compose_ageing_error(b,c))))
obs_close(observed_age_composition(n,e),age_composition(apply_ageing_error(n,e)))
obs_close(observed_age_composition(n,e),observed_age_composition(n*100,e))
obs_close(observed_age_composition(c(1e308,1e308),matrix(1,2,1)),1)
m<-ageing_error_normal(c(1,2,3),c(.5,1,0),c(-Inf,1.5,2.5,Inf))
obs_close(ae_flat(m),ae_flat(ageing_error_normal(c(11,12,13),c(.5,1,0),c(-Inf,11.5,12.5,Inf))))
obs_close(ae_flat(m),ae_flat(ageing_error_normal(c(10,20,30),c(5,10,0),c(-Inf,15,25,Inf))))
obs_error(function() validate_ageing_error(t(e)))
copied<-validate_ageing_error(e);copied[1,1]<-0;stopifnot(e[1,1]==.8,n[1]==100)
for(bad in list(TRUE,1i,"1",NULL)) {
 obs_error(function() apply_ageing_error(bad,matrix(1,1,1)))
 obs_error(function() validate_ageing_error(matrix(bad,1,1)))
 obs_error(function() ageing_error_normal(bad,1,c(-Inf,Inf)))
}
# Base R CDF independently checks the nondegenerate normal rows.
raw<-rbind(diff(pnorm(c(-Inf,1.5,2.5,Inf),1,.5)),diff(pnorm(c(-Inf,1.5,2.5,Inf),2,1)))
obs_close(ae_flat(m[1:2,]),ae_flat(raw))
cat("Ageing-error references, direction, conservation and composition checks passed\n")
