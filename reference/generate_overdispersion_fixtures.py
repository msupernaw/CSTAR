"""Independent high-precision log-gamma formula, moments and boundary references."""
import csv
import math
from functools import lru_cache
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
HALF=D('0.9189385332046727417803297364056176398613974736377834128171515404827656959272603976947432986359541976')
# B_2k/(2k*(2k-1)); direct Stirling expansion after recurrence to >=64.
COEFFICIENTS=[(1,12),(-1,360),(1,1260),(-1,1680),(1,1188),(-691,360360),(1,156),(-3617,122400),(43867,244188),(-174611,125400)]
@lru_cache(maxsize=None)
def lgamma(x):
    product=D(1)
    while x<64:
        product*=x;x+=1
    shift=-product.ln()
    return (x-D('.5'))*x.ln()-x+HALF+sum((D(a)/D(b)/x**(2*k+1) for k,(a,b) in enumerate(COEFFICIENTS)),D(0))+shift

def encode(x):
    if isinstance(x,(list,tuple)):return '|'.join(encode(v) for v in x) if x else '~'
    if isinstance(x,D):
        if x.is_infinite():return 'Inf' if x>0 else '-Inf'
        return format(x,'.35g') if float(x)!=0 else '0'
    return str(x)
def write(file,header,rows):
    with (ROOT/'tests/fixtures'/file).open('w',newline='') as stream:
        w=csv.writer(stream,lineterminator='\n');w.writerow(header);w.writerows([[encode(v) for v in r] for r in rows])
def decs(v):return [D(str(x)) for x in v]
def scaled(d,v):return D(0) if d==0 and v==0 else (D('Infinity').copy_sign(d) if v==0 else d/v.sqrt())

with localcontext() as ctx:
    ctx.prec=900
    cases=[];expected=[];ess=[]
    def add(name,counts,probabilities,theta,nll=True,diag=True,analytic=None):
        c=decs(counts);raw=decs(probabilities);t=D(str(theta));n=sum(c);p=[q/sum(raw) for q in raw]
        if not nll:value='error'
        elif n==0:value=D(0)
        elif any(x>0 and q==0 for x,q in zip(c,p)):value=D('Infinity')
        elif analytic is not None:value=analytic
        elif sum(q>0 for q in p)==1:value=D(0)
        elif sum(x>0 for x in c)==1 and max(p)==1 and min(q for q in p if q>0)<D('1e-100'):
            # Retain tiny mass even when fixed-precision normalization rounds it away.
            i=next(i for i,x in enumerate(c) if x>0);missing=sum(q for j,q in enumerate(raw) if j!=i)/sum(raw)
            value=missing+sum(t*missing/(t+j) for j in range(1,int(n)))
        else:
            value=-lgamma(n+1)+sum(lgamma(x+1) for x in c)+lgamma(t+n)-lgamma(t)
            value+=sum(lgamma(t*q)-lgamma(t*q+x) for x,q in zip(c,p) if x>0)
            if abs(value)<D('1e-60'):value=D(0)
        cases.append([name,c,raw,t,value,'yes' if diag and n>0 else 'error'])
        if diag and n>0:
            inflation=(t+n)/(t+1)
            # Diagnostics use rounded probabilities, matching their documented floating-point moments.
            p=[D.from_float(float(q)) for q in p]
            e=[n*q for q in p];v=[n*q*(1-q)*inflation for q in p];d=[x-y for x,y in zip(c,e)]
            fields=dict(sample_size=n,concentration=t,variance_inflation=inflation,effective_sample_size=n/inflation,probabilities=p,observed_proportions=[x/n for x in c],expected_counts=e,count_variances=v,raw_residuals=d,standardized_residuals=[scaled(x,y) for x,y in zip(d,v)])
            expected.extend([name,k,val] for k,val in fields.items())
    for t in ['.001','.1','1','2','6','12','100','1e4','1e12','1e100','1e308']:
        add('balanced_'+t,[2,3,5],[.2,.3,.5],t)
    add('scipy_example',[1,2,3],[.25,D(1)/3,D(5)/12],12)
    for t in ['1e-308','.1','1','10','1e308']:
        add('single_'+t,[0,10],[.4,.6],t)
        add('one_'+t,[0,1,0],[.2,.3,.5],t)
    add('underflow_alpha',[2,3],['1e-308',1],'1e-308')
    add('subnormal_theta',[2,3],[.25,.75],D.from_float(float('5e-324')))
    add('tiny_probability',[2,3],['1e-308',1],20)
    add('zero_cells',[2,0,3],[.4,0,.6],2)
    add('impossible',[1,9],[0,1],2)
    add('degenerate',[0,10],[0,1],'.001')
    add('empty_sample',[0,0],[.3,.7],2)
    add('roundoff',[2,3],['.4','.6000000000001'],5)
    add('tiny_mass',[10,0],[1,'1e-308'],2)
    add('uniform_beta_binomial',[500000,500000],[.5,.5],2,analytic=D(1000001).ln())
    add('large_diagnostics',[4503599627370495,4503599627370496],[.5,.5],2,nll=False)
    # Domain errors apply to both likelihood and diagnostics.
    invalid=[('empty',[],[],1),('mismatch',[1,2],[1],1),('negative_count',[-1,2],[.5,.5],1),('fractional',[.5,1.5],[.5,.5],1),('bad_sum',[1,2],[.3,.3],1),('negative_p',[1,2],[-.1,1.1],1),('p_gt_one',[1],[1.0000000000001],1),('zero_theta',[1],[1],0),('negative_theta',[1],[1],-1),('inf_theta',[1],[1],'Inf'),('nan_theta',[1],[1],'NaN'),('count_inf',['Inf'],[1],1),('p_nan',[1],['NaN'],1),('count_limit',[9007199254740992],[1],1)]
    for name,c,p,t in invalid:cases.append([name,c,p,t,'error','error'])
    cases.append(['likelihood_limit',[1000001],[1],2,'error','yes'])
    # Explicit residual fields for the separate likelihood-cap case.
    fields=dict(sample_size=D(1000001),concentration=D(2),variance_inflation=D(1000003)/3,effective_sample_size=D(3000003)/1000003,probabilities=[D(1)],observed_proportions=[D(1)],expected_counts=[D(1000001)],count_variances=[D(0)],raw_residuals=[D(0)],standardized_residuals=[D(0)])
    expected.extend(['likelihood_limit',k,v] for k,v in fields.items())
    for n in [0,1,2,100,1000000,9007199254740991]:
        for t in ['1e-308','.1','1','100','1e308']:
            nd=D(n);td=D(t);ess.append([n,td,D(0) if n==0 else nd*(1+td)/(nd+td)])
    for n,t in [(-1,1),(.5,1),(9007199254740992,1),(1,0),(1,-1),(1,'Inf'),('NaN',1)]:ess.append([n,t,'error'])
    write('dirichlet_multinomial_cases.csv',['case','counts','probabilities','concentration','expected_nll','diagnostics'],cases)
    write('dirichlet_multinomial_expected.csv',['case','field','expected'],expected)
    write('dirichlet_multinomial_ess.csv',['sample_size','concentration','expected'],ess)
    print(len(cases),'likelihood cases;',len(expected),'diagnostic fields;',len(ess),'effective sample size cases')
