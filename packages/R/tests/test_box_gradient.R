results<-list();cases<-obs_rows('box_gradient_cases.csv')
for(i in seq_len(nrow(cases))) {
 r<-cases[i,];args<-c(lapply(r[c('parameters','gradient','lower','upper')],obs_vec),list(as.numeric(r$gradient_tolerance)))
 if(r$status=='error') obs_error(function() do.call(box_gradient_diagnostics,args)) else results[[r$case]]<-do.call(box_gradient_diagnostics,args)
}
expected<-obs_rows('box_gradient_expected.csv')
for(i in seq_len(nrow(expected))) {
 r<-expected[i,];v<-results[[r$case]][[r$field]];e<-strsplit(r$expected,'|',fixed=TRUE)[[1]]
 if(all(e %in% c('true','false'))) stopifnot(identical(as.logical(v),e=='true')) else stopifnot(identical(as.double(v),obs_vec(r$expected)))
}
for(target in c(-2,0,.25,.5,1,3)) for(x in c(0,.25,.5,.75,1)) {
 r<-box_gradient_diagnostics(x,2*(x-target),0,1,0)
 stopifnot(r$stationary==(x==min(1,max(0,target))),r$kkt_inf_norm<=r$gradient_inf_norm)
 if(!r$stationary) {next_x<-x-sign(r$kkt_gradient)*1e-6;stopifnot(next_x>=0,next_x<=1,(next_x-target)^2<(x-target)^2)}
}
p<-c(0,1,2);g<-c(2,-4,-4);lo<-c(0,-2,2);hi<-c(2,1,2);r<-box_gradient_diagnostics(p,g,lo,hi,0)
stopifnot(r$stationary,r$gradient_inf_norm==4)
r$parameters[1]<-99;r$gradient[1]<-99;r$lower[1]<-99;r$upper[1]<-99
stopifnot(identical(p,c(0,1,2)),identical(g,c(2,-4,-4)),identical(lo,c(0,-2,2)),identical(hi,c(2,1,2)))
for(i in 1:4) {args<-list(0,0,-1,1);args[[i]]<-TRUE;obs_error(function() do.call(box_gradient_diagnostics,args))}
obs_error(function() box_gradient_diagnostics(0,0,-1,1,TRUE))
cat('Box gradient references, convex optimality and domain checks passed\n')
