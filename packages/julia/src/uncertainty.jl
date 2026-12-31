# Dependency-free local curvature; specs/uncertainty.md.
function _unc_matrix(x)
 _obs_check(x isa AbstractMatrix && size(x,1)>0 && size(x,2)>0);return [_obs_finite(x[i,j])[1] for i in axes(x,1),j in axes(x,2)]
end
function _unc_symmetric(values,tolerance)
 a=_unc_matrix(values);n=size(a,1);_obs_check(size(a,2)==n);t,=_obs_finite(tolerance);_obs_check(0<=t<1)
 scale=maximum(abs,a);asym=scale==0 ? 0.0 : maximum(abs.(a./scale.-permutedims(a)./scale))
 h=[a[i,j]==a[j,i] ? a[i,j] : a[i,j]/2+a[j,i]/2 for i in 1:n,j in 1:n]
 return h,asym,asym<=t
end
function finite_difference_hessian(gradient,parameters,relative_step=1e-5,symmetry_tolerance=1e-6)
 x=_fit_vector(parameters);step,=_obs_finite(relative_step);_obs_check(applicable(gradient,x)&&0<step<=.1&&length(x)<=(2147483647-1)/2)
 g0=_fit_vector(gradient(copy(x)));n=length(x);_obs_check(length(g0)==n);raw=zeros(n,n);forward=Float64[];backward=Float64[]
 for j in eachindex(x)
  h=step*max(1,abs(x[j]));xp=x[j]+h;xm=x[j]-h;_obs_check(isfinite(xp)&&isfinite(xm)&&xm<x[j]<xp)
  hf=xp-x[j];hb=x[j]-xm;plus=copy(x);minus=copy(x);plus[j]=xp;minus[j]=xm
  gp=_fit_vector(gradient(plus));gm=_fit_vector(gradient(minus));_obs_check(length(gp)==length(gm)==n)
  for i in 1:n
   sf,sb=_obs_finite(normal_residual(gp[i],g0[i],hf),normal_residual(g0[i],gm[i],hb));raw[i,j]=_obs_finite(hb/(hf+hb)*sf+hf/(hf+hb)*sb)[1]
  end
  push!(forward,hf);push!(backward,hb)
 end
 symmetric,asym,passed=_unc_symmetric(raw,symmetry_tolerance)
 return (parameters=x,gradient=g0,raw_hessian=raw,hessian=symmetric,forward_steps=forward,backward_steps=backward,evaluations=2*n+1,relative_step=step,symmetry_tolerance=Float64(symmetry_tolerance),relative_asymmetry=asym,symmetry_passed=passed)
end
function _unc_factor(values,symmetry_tolerance,pivot_tolerance)
 h,asym,symmetric=_unc_symmetric(values,symmetry_tolerance);n=size(h,1)
 info=(hessian=h,relative_asymmetry=asym,symmetry_passed=symmetric,minimum_scaled_pivot=nothing,status="ok")
 fail(status)=((;info...,status=status),nothing,nothing,nothing)
 !symmetric && return fail("not_symmetric")
 any(h[i,i]<=0 for i in 1:n) && return fail("not_positive_definite")
 logs=[log(h[i,i])/2 for i in 1:n];a=zeros(n,n)
 for i in 1:n
  a[i,i]=1
  for j in 1:i-1
   if h[i,j]==0
    v=0.0
   else
    lv=log(abs(h[i,j]))-logs[i]-logs[j];lv>1 && return fail("not_positive_definite");v=copysign(exp(lv),h[i,j])
   end
   a[i,j]=a[j,i]=v
  end
 end
 l=zeros(n,n);minimum=1.0
 for i in 1:n,j in 1:i
  v=a[i,j]-_obs_sum(l[i,k]*l[j,k] for k in 1:j-1)
  !isfinite(v) && return fail("not_positive_definite")
  if i==j
   minimum=min(minimum,v);info=(;info...,minimum_scaled_pivot=minimum)
   v<0 && return fail("not_positive_definite")
   v<=pivot_tolerance && return fail("near_singular")
   l[i,j]=sqrt(v)
  else
   l[i,j]=v/l[j,j]
  end
 end
 return info,a,l,logs
end
_unc_norm(a)=maximum(begin s=maximum(abs,row);s==0 ? 0.0 : s*_obs_sum(abs(v)/s for v in row) end for row in eachrow(a))
function covariance_from_hessian(hessian,symmetry_tolerance=1e-8,pivot_tolerance=1e-12,condition_limit=1e12,residual_tolerance=1e-8)
 pt,cl,rt=_obs_finite(pivot_tolerance,condition_limit,residual_tolerance);_obs_check(0<=pt<1&&cl>=1&&rt>=0)
 info,a,l,logs=_unc_factor(hessian,symmetry_tolerance,pt)
 info=(;info...,scaled_condition=nothing,inverse_residual=nothing,covariance=nothing,standard_errors=nothing,correlation=nothing,success=false,symmetry_tolerance=Float64(symmetry_tolerance),pivot_tolerance=pt,condition_limit=cl,residual_tolerance=rt)
 info.status!="ok" && return info
 n=size(a,1);inverse=zeros(n,n)
 for column in 1:n
  y=zeros(n);x=zeros(n)
  for i in 1:n;y[i]=((i==column ? 1.0 : 0.0)-_obs_sum(l[i,k]*y[k] for k in 1:i-1))/l[i,i];end
  for i in n:-1:1;x[i]=(y[i]-_obs_sum(l[k,i]*x[k] for k in i+1:n))/l[i,i];end
  inverse[:,column]=x
 end
 !all(isfinite,inverse) && return (;info...,status="near_singular")
 inverse=inverse./2+permutedims(inverse)./2;condition=_unc_norm(a)*_unc_norm(inverse);info=(;info...,scaled_condition=condition)
 (!isfinite(condition)||condition>cl) && return (;info...,status="near_singular")
 errors=[abs(_obs_sum(a[i,k]*inverse[k,j] for k in 1:n)-(i==j ? 1 : 0)) for i in 1:n,j in 1:n];residual=maximum(isfinite(e) ? e : Inf for e in errors);info=(;info...,inverse_residual=residual)
 (!isfinite(residual)||residual>rt) && return (;info...,status="inaccurate_inverse")
 cov=zeros(n,n)
 for i in 1:n,j in 1:i
  v=inverse[i,j];v=v==0 ? 0.0 : copysign(exp(log(abs(v))-logs[i]-logs[j]),v)
  (!isfinite(v)||(i==j&&v<=0)) && return (;info...,status="unrepresentable_covariance")
  cov[i,j]=cov[j,i]=v
 end
 se=[sqrt(cov[i,i]) for i in 1:n]
 correlation=[i==j ? 1.0 : clamp(inverse[i,j]/sqrt(inverse[i,i])/sqrt(inverse[j,j]),-1,1) for i in 1:n,j in 1:n]
 return (;info...,covariance=cov,standard_errors=se,correlation=correlation,success=true)
end
function delta_method_covariance(covariance,jacobian,symmetry_tolerance=1e-8)
 info,a,l,logs=_unc_factor(covariance,symmetry_tolerance,0.0);_obs_check(info.status=="ok");j=_unc_matrix(jacobian);n=size(l,1);_obs_check(size(j,2)==n);b=zeros(size(j,1),n)
 for row in axes(j,1),k in 1:n
  terms=[_obs_finite(j[row,i]*(exp(logs[i])*l[i,k]))[1] for i in k:n];b[row,k]=_obs_finite(_obs_sum(terms))[1]
 end
 cov=zeros(size(j,1),size(j,1))
 for i in axes(j,1),k in 1:i
  v=_obs_finite(_obs_sum(_obs_finite(b[i,r]*b[k,r])[1] for r in 1:n))[1];cov[i,k]=cov[k,i]=v
 end
 return (covariance=cov,standard_errors=[sqrt(cov[i,i]) for i in axes(j,1)],jacobian=j)
end
function wald_intervals(estimates,standard_errors,critical_value=1.959963984540054)
 x=_fit_vector(estimates);se=_fit_vector(standard_errors);z,=_obs_finite(critical_value);_obs_check(length(x)==length(se)&&all(s->s>=0,se)&&z>0)
 lower=x.-z.*se;upper=x.+z.*se;_obs_check(all(isfinite,lower)&&all(isfinite,upper))
 return (estimates=x,standard_errors=se,critical_value=z,lower=lower,upper=upper)
end
