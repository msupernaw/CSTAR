# Dependency-free local curvature; specs/uncertainty.md.
.unc_matrix <- function(x) {.obs_check(is.matrix(x)&&is.numeric(x)&&!is.complex(x)&&nrow(x)>0&&ncol(x)>0&&all(is.finite(x)));matrix(as.double(x),nrow(x),ncol(x))}
.unc_symmetric <- function(x,tolerance) {
 a<-.unc_matrix(x);.obs_check(nrow(a)==ncol(a));t<-.obs_finite(tolerance)[1];.obs_check(t>=0&&t<1)
 scale<-max(abs(a));asym<-if(scale==0) 0 else max(abs(a/scale-t(a)/scale));h<-a
 for(i in seq_len(nrow(a))) for(j in seq_len(ncol(a))) h[i,j]<-if(a[i,j]==a[j,i]) a[i,j] else a[i,j]/2+a[j,i]/2
 list(h=h,asym=asym,passed=asym<=t)
}
finite_difference_hessian <- function(gradient,parameters,relative_step=1e-5,symmetry_tolerance=1e-6) {
 .obs_check(is.function(gradient));x<-.fit_vector(parameters);step<-.obs_finite(relative_step)[1];.obs_check(step>0&&step<=.1&&length(x)<=(2147483647-1)/2)
 g0<-.fit_vector(gradient(x));n<-length(x);.obs_check(length(g0)==n);raw<-matrix(0,n,n);forward<-backward<-numeric(n)
 for(j in seq_len(n)) {
  h<-step*max(1,abs(x[j]));xp<-x[j]+h;xm<-x[j]-h;.obs_check(is.finite(xp)&&is.finite(xm)&&xm<x[j]&&x[j]<xp)
  hf<-xp-x[j];hb<-x[j]-xm;plus<-minus<-x;plus[j]<-xp;minus[j]<-xm
  gp<-.fit_vector(gradient(plus));gm<-.fit_vector(gradient(minus));.obs_check(length(gp)==n&&length(gm)==n)
  for(i in seq_len(n)) {v<-.obs_finite(normal_residual(gp[i],g0[i],hf),normal_residual(g0[i],gm[i],hb));raw[i,j]<-.obs_finite(hb/(hf+hb)*v[1]+hf/(hf+hb)*v[2])[1]}
  forward[j]<-hf;backward[j]<-hb
 }
 s<-.unc_symmetric(raw,symmetry_tolerance)
 list(parameters=x,gradient=g0,raw_hessian=raw,hessian=s$h,forward_steps=forward,backward_steps=backward,evaluations=2*n+1,relative_step=step,symmetry_tolerance=as.double(symmetry_tolerance),relative_asymmetry=s$asym,symmetry_passed=s$passed)
}
.unc_factor <- function(values,symmetry_tolerance,pivot_tolerance) {
 s<-.unc_symmetric(values,symmetry_tolerance);h<-s$h;n<-nrow(h)
 info<-list(hessian=h,relative_asymmetry=s$asym,symmetry_passed=s$passed,minimum_scaled_pivot=NULL,status="ok")
 fail<-function(status) {info$status<-status;list(info=info,a=NULL,l=NULL,logs=NULL)}
 if(!s$passed) return(fail("not_symmetric"))
 if(any(diag(h)<=0)) return(fail("not_positive_definite"))
 logs<-log(diag(h))/2;a<-diag(1,n)
 for(i in seq_len(n)) if(i>1) for(j in seq_len(i-1)) {
  if(h[i,j]==0) v<-0 else {lv<-log(abs(h[i,j]))-logs[i]-logs[j];if(lv>1) return(fail("not_positive_definite"));v<-sign(h[i,j])*exp(lv)}
  a[i,j]<-a[j,i]<-v
 }
 l<-matrix(0,n,n);minimum<-1
 for(i in seq_len(n)) for(j in seq_len(i)) {
  keep<-if(j==1) integer() else seq_len(j-1);v<-a[i,j]-.obs_sum(l[i,keep]*l[j,keep])
  if(!is.finite(v)) return(fail("not_positive_definite"))
  if(i==j) {
   minimum<-min(minimum,v);info$minimum_scaled_pivot<-minimum
   if(v<0) return(fail("not_positive_definite"))
   if(v<=pivot_tolerance) return(fail("near_singular"))
   l[i,j]<-sqrt(v)
  } else l[i,j]<-v/l[j,j]
 }
 list(info=info,a=a,l=l,logs=logs)
}
.unc_norm <- function(a) max(vapply(seq_len(nrow(a)),function(i) {s<-max(abs(a[i,]));if(s==0) 0 else s*.obs_sum(abs(a[i,])/s)},numeric(1)))
covariance_from_hessian <- function(hessian,symmetry_tolerance=1e-8,pivot_tolerance=1e-12,condition_limit=1e12,residual_tolerance=1e-8) {
 args<-.obs_finite(pivot_tolerance,condition_limit,residual_tolerance);pt<-args[1];cl<-args[2];rt<-args[3];.obs_check(pt>=0&&pt<1&&cl>=1&&rt>=0)
 f<-.unc_factor(hessian,symmetry_tolerance,pt);info<-c(f$info,list(scaled_condition=NULL,inverse_residual=NULL,covariance=NULL,standard_errors=NULL,correlation=NULL,success=FALSE,symmetry_tolerance=as.double(symmetry_tolerance),pivot_tolerance=pt,condition_limit=cl,residual_tolerance=rt))
 if(info$status!="ok") return(info)
 a<-f$a;l<-f$l;logs<-f$logs;n<-nrow(a);inverse<-matrix(0,n,n)
 for(column in seq_len(n)) {
  y<-x<-numeric(n)
  for(i in seq_len(n)) {k<-if(i==1) integer() else seq_len(i-1);y[i]<-((if(i==column) 1 else 0)-.obs_sum(l[i,k]*y[k]))/l[i,i]}
  for(i in rev(seq_len(n))) {k<-if(i==n) integer() else seq.int(i+1,n);x[i]<-(y[i]-.obs_sum(l[k,i]*x[k]))/l[i,i]}
  inverse[,column]<-x
 }
 if(any(!is.finite(inverse))) {info$status<-"near_singular";return(info)}
 inverse<-inverse/2+t(inverse)/2;condition<-.unc_norm(a)*.unc_norm(inverse);info$scaled_condition<-condition
 if(!is.finite(condition)||condition>cl) {info$status<-"near_singular";return(info)}
 residual<-0
 for(i in seq_len(n)) for(j in seq_len(n)) {e<-abs(.obs_sum(a[i,]*inverse[,j])-(if(i==j) 1 else 0));residual<-max(residual,if(is.finite(e)) e else Inf)}
 info$inverse_residual<-residual
 if(!is.finite(residual)||residual>rt) {info$status<-"inaccurate_inverse";return(info)}
 cov<-matrix(0,n,n)
 for(i in seq_len(n)) for(j in seq_len(i)) {
  v<-inverse[i,j];v<-if(v==0) 0 else sign(v)*exp(log(abs(v))-logs[i]-logs[j])
  if(!is.finite(v)||(i==j&&v<=0)) {info$status<-"unrepresentable_covariance";return(info)}
  cov[i,j]<-cov[j,i]<-v
 }
 correlation<-matrix(0,n,n)
 for(i in seq_len(n)) for(j in seq_len(n)) correlation[i,j]<-if(i==j) 1 else max(-1,min(1,inverse[i,j]/sqrt(inverse[i,i])/sqrt(inverse[j,j])))
 info$covariance<-cov;info$standard_errors<-sqrt(diag(cov));info$correlation<-correlation;info$success<-TRUE;info
}
delta_method_covariance <- function(covariance,jacobian,symmetry_tolerance=1e-8) {
 f<-.unc_factor(covariance,symmetry_tolerance,0);.obs_check(f$info$status=="ok");j<-.unc_matrix(jacobian);n<-nrow(f$l);.obs_check(ncol(j)==n)
 b<-matrix(0,nrow(j),n)
 for(row in seq_len(nrow(j))) for(k in seq_len(n)) {idx<-seq.int(k,n);terms<-j[row,idx]*(exp(f$logs[idx])*f$l[idx,k]);.obs_check(all(is.finite(terms)));b[row,k]<-.obs_finite(.obs_sum(terms))[1]}
 cov<-matrix(0,nrow(j),nrow(j))
 for(i in seq_len(nrow(j))) for(k in seq_len(i)) {terms<-b[i,]*b[k,];.obs_check(all(is.finite(terms)));v<-.obs_finite(.obs_sum(terms))[1];cov[i,k]<-cov[k,i]<-v}
 list(covariance=cov,standard_errors=sqrt(diag(cov)),jacobian=j)
}
wald_intervals <- function(estimates,standard_errors,critical_value=1.959963984540054) {
 x<-.fit_vector(estimates);se<-.fit_vector(standard_errors);z<-.obs_finite(critical_value)[1];.obs_check(length(x)==length(se)&&all(se>=0)&&z>0)
 lower<-x-z*se;upper<-x+z*se;.obs_check(all(is.finite(lower))&&all(is.finite(upper)))
 list(estimates=x,standard_errors=se,critical_value=z,lower=lower,upper=upper)
}
