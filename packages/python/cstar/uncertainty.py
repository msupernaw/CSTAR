"""Dependency-free local curvature and uncertainty; specs/uncertainty.md."""
import math
from .observations import _check,_finite,_sum,normal_residual
from .fit_diagnostics import _vector


def _matrix(values):
    try:rows=[_vector(row) for row in values]
    except TypeError as error:raise ValueError('Expected a finite matrix') from error
    _check(len(rows)>0 and all(len(r)==len(rows[0]) for r in rows))
    return rows


def _symmetric(values,tolerance):
    a=_matrix(values);n=len(a);_check(len(a[0])==n)
    t,=_finite(tolerance);_check(0<=t<1)
    scale=max(abs(x) for r in a for x in r)
    asym=max(abs(a[i][j]/scale-a[j][i]/scale) for i in range(n) for j in range(n)) if scale else 0.0
    h=[[a[i][j] if a[i][j]==a[j][i] else a[i][j]/2+a[j][i]/2 for j in range(n)] for i in range(n)]
    return h,asym,asym<=t


def finite_difference_hessian(gradient,parameters,relative_step=1e-5,symmetry_tolerance=1e-6):
    """Differentiate a gradient callback in optimizer coordinates, retaining raw asymmetry."""
    _check(callable(gradient));x=_vector(parameters);step,=_finite(relative_step);_check(0<step<=.1)
    _check(len(x)<=(2147483647-1)//2);g0=_vector(gradient(x[:]));n=len(x);_check(len(g0)==n)
    raw=[[0.0]*n for _ in x];forward=[];backward=[]
    for j,value in enumerate(x):
        h=step*max(1,abs(value));xp=value+h;xm=value-h
        _check(math.isfinite(xp) and math.isfinite(xm) and xm<value<xp)
        hf=xp-value;hb=value-xm;plus=x[:];minus=x[:];plus[j]=xp;minus[j]=xm
        gp=_vector(gradient(plus));gm=_vector(gradient(minus));_check(len(gp)==len(gm)==n)
        for i in range(n):
            sf,sb=_finite(normal_residual(gp[i],g0[i],hf),normal_residual(g0[i],gm[i],hb))
            raw[i][j]=_finite(hb/(hf+hb)*sf+hf/(hf+hb)*sb)[0]
        forward.append(hf);backward.append(hb)
    symmetric,asym,passed=_symmetric(raw,symmetry_tolerance)
    return dict(parameters=x,gradient=g0,raw_hessian=raw,hessian=symmetric,forward_steps=forward,backward_steps=backward,
                evaluations=2*n+1,relative_step=step,symmetry_tolerance=float(symmetry_tolerance),relative_asymmetry=asym,symmetry_passed=passed)


def _factor(values,symmetry_tolerance,pivot_tolerance):
    h,asym,symmetric=_symmetric(values,symmetry_tolerance);n=len(h)
    info=dict(hessian=h,relative_asymmetry=asym,symmetry_passed=symmetric,minimum_scaled_pivot=None,status='ok')
    if not symmetric:info['status']='not_symmetric';return info,None,None,None
    if any(h[i][i]<=0 for i in range(n)):info['status']='not_positive_definite';return info,None,None,None
    logs=[math.log(h[i][i])/2 for i in range(n)];a=[[0.0]*n for _ in h]
    for i in range(n):
        a[i][i]=1.0
        for j in range(i):
            if h[i][j]==0:v=0.0
            else:
                logvalue=math.log(abs(h[i][j]))-logs[i]-logs[j]
                if logvalue>1:info['status']='not_positive_definite';return info,None,None,None
                v=math.copysign(math.exp(logvalue),h[i][j])
            a[i][j]=a[j][i]=v
    l=[[0.0]*n for _ in h];minimum=1.0
    for i in range(n):
        for j in range(i+1):
            v=a[i][j]-_sum(l[i][k]*l[j][k] for k in range(j))
            if not math.isfinite(v):info['status']='not_positive_definite';return info,None,None,None
            if i==j:
                minimum=min(minimum,v);info['minimum_scaled_pivot']=minimum
                if v<0:info['status']='not_positive_definite';return info,None,None,None
                if v<=pivot_tolerance:info['status']='near_singular';return info,None,None,None
                l[i][j]=math.sqrt(v)
            else:l[i][j]=v/l[j][j]
    return info,a,l,logs


def covariance_from_hessian(hessian,symmetry_tolerance=1e-8,pivot_tolerance=1e-12,condition_limit=1e12,residual_tolerance=1e-8):
    """Invert checked positive curvature; failed checks return no covariance, never a ridge/pseudoinverse."""
    pt,cl,rt=_finite(pivot_tolerance,condition_limit,residual_tolerance);_check(0<=pt<1 and cl>=1 and rt>=0)
    info,a,l,logs=_factor(hessian,symmetry_tolerance,pt)
    info.update(scaled_condition=None,inverse_residual=None,covariance=None,standard_errors=None,correlation=None,success=False,
                symmetry_tolerance=float(symmetry_tolerance),pivot_tolerance=pt,condition_limit=cl,residual_tolerance=rt)
    if info['status']!='ok':return info
    n=len(a);inverse=[[0.0]*n for _ in a]
    for column in range(n):
        y=[0.0]*n;x=[0.0]*n
        for i in range(n):y[i]=((1.0 if i==column else 0.0)-_sum(l[i][k]*y[k] for k in range(i)))/l[i][i]
        for i in reversed(range(n)):x[i]=(y[i]-_sum(l[k][i]*x[k] for k in range(i+1,n)))/l[i][i]
        for i in range(n):inverse[i][column]=x[i]
    if any(not math.isfinite(v) for row in inverse for v in row):info['status']='near_singular';return info
    inverse=[[inverse[i][j]/2+inverse[j][i]/2 for j in range(n)] for i in range(n)]
    norm=lambda matrix:max((max(map(abs,row))*_sum(abs(v)/max(map(abs,row)) for v in row)) if any(row) else 0.0 for row in matrix)
    condition=norm(a)*norm(inverse)
    info['scaled_condition']=condition
    if not math.isfinite(condition) or condition>cl:info['status']='near_singular';return info
    errors=[abs(_sum(a[i][k]*inverse[k][j] for k in range(n))-(1 if i==j else 0)) for i in range(n) for j in range(n)]
    residual=max(e if math.isfinite(e) else math.inf for e in errors)
    info['inverse_residual']=residual
    if not math.isfinite(residual) or residual>rt:info['status']='inaccurate_inverse';return info
    cov=[[0.0]*n for _ in a]
    for i in range(n):
        for j in range(i+1):
            v=inverse[i][j]
            try:v=0.0 if v==0 else math.copysign(math.exp(math.log(abs(v))-logs[i]-logs[j]),v)
            except OverflowError:info['status']='unrepresentable_covariance';return info
            if not math.isfinite(v) or (i==j and v<=0):info['status']='unrepresentable_covariance';return info
            cov[i][j]=cov[j][i]=v
    se=[math.sqrt(cov[i][i]) for i in range(n)]
    correlation=[[1.0 if i==j else max(-1.0,min(1.0,inverse[i][j]/math.sqrt(inverse[i][i])/math.sqrt(inverse[j][j]))) for j in range(n)] for i in range(n)]
    info.update(covariance=cov,standard_errors=se,correlation=correlation,success=True)
    return info


def delta_method_covariance(covariance,jacobian,symmetry_tolerance=1e-8):
    """J Cov J' with rows=derived quantities, columns=input coordinates; input covariance must be SPD."""
    info,a,l,logs=_factor(covariance,symmetry_tolerance,0.0);_check(info['status']=='ok')
    j=_matrix(jacobian);n=len(l);_check(len(j[0])==n);b=[]
    for row in j:
        output=[]
        for k in range(n):
            terms=[_finite(row[i]*(math.exp(logs[i])*l[i][k]))[0] for i in range(k,n)]
            output.append(_finite(_sum(terms))[0])
        b.append(output)
    cov=[[0.0]*len(j) for _ in j]
    for i in range(len(j)):
        for k in range(i+1):
            value=_finite(_sum(_finite(b[i][r]*b[k][r])[0] for r in range(n)))[0]
            cov[i][k]=cov[k][i]=value
    return dict(covariance=cov,standard_errors=[math.sqrt(cov[i][i]) for i in range(len(j))],jacobian=j)


def wald_intervals(estimates,standard_errors,critical_value=1.959963984540054):
    """Explicit symmetric Wald intervals in the supplied coordinate system."""
    x=_vector(estimates);se=_vector(standard_errors);z,=_finite(critical_value)
    _check(len(x)==len(se) and all(s>=0 for s in se) and z>0)
    lower=[];upper=[]
    for v,s in zip(x,se):
        lo,hi=_finite(v-z*s,v+z*s);lower.append(lo);upper.append(hi)
    return dict(estimates=x,standard_errors=se,critical_value=z,lower=lower,upper=upper)


__all__=['finite_difference_hessian','covariance_from_hessian','delta_method_covariance','wald_intervals']
