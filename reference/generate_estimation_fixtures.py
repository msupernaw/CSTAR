"""Independent Decimal scalar transforms and exact objective accounting."""
import csv,math
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def dec(x):return D.from_float(float(x))
def enc(x):
    if isinstance(x,(list,tuple)):return '|'.join(enc(y) for y in x) if x else '~'
    if isinstance(x,D):
        if x.is_infinite():return 'Inf' if x>0 else '-Inf'
        if x.is_nan():return 'NaN'
        return format(x,'.35g')
    return str(x)
def write(name,header,rows):
    with (ROOT/'tests/fixtures'/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows([[enc(x) for x in row] for row in rows])
with localcontext() as ctx:
 ctx.prec=800
 cases=[]
 def add(routine,x,lower='~',upper='~',error=False):
    x=dec(x);l=dec(lower) if lower!='~' else lower;h=dec(upper) if upper!='~' else upper
    if error:y='error'
    elif routine=='positive_transform':
        y=x.exp()
        if not math.isfinite(float(y)) or float(y)==0:y='error'
    elif routine=='inverse_positive_transform':y=x.ln()
    elif routine=='bounded_transform':
        y=l+(h-l)/(1+(-x).exp())
        if not float(l)<float(y)<float(h):y='error'
    elif routine=='inverse_bounded_transform':y=(x-l).ln()-(h-x).ln()
    elif routine=='positive_log_jacobian':y=x
    else:y=(h-l).ln()-abs(x)-2*(1+(-abs(x)).exp()).ln()
    # Round-trip input tokens avoid long-decimal parser differences near a floating endpoint.
    token=lambda v: enc(v) if not isinstance(v,D) or not v.is_finite() else repr(float(v))
    cases.append([routine,token(x),token(l),token(h),y])
 for x in [-1000,-745,-700,-20,-1,0,1,20,700,710,1000]:add('positive_transform',x)
 for x in [float('5e-324'),1e-308,.01,1,100,1e308]:add('inverse_positive_transform',x)
 for l,h in [(0,1),(-2,5),(-1e308,1e308),(1e-308,2e-308),(-1e308,-.5e308)]:
    for x in [-40,-5,0,5,40]:add('bounded_transform',x,l,h)
 for x,l,h in [(.25,0,1),(.75,0,1),(0,-2,5),(-1e308,-1.5e308,1.5e308),(1e308,-1.5e308,1.5e308),(1.5e-308,1e-308,2e-308),(.999,0,1)]:add('inverse_bounded_transform',x,l,h)
 for x in [-1e308,-1000,-20,0,20,1000,1e308]:
    add('positive_log_jacobian',x)
    add('bounded_log_jacobian',x,-2,5)
 add('bounded_log_jacobian',0,-1e308,1e308)
 for routine in ['positive_transform','inverse_positive_transform','positive_log_jacobian']:
    for x in ['NaN','Inf','-Inf']:add(routine,x,error=True)
 for x in [0,-1]:add('inverse_positive_transform',x,error=True)
 for routine in ['bounded_transform','inverse_bounded_transform','bounded_log_jacobian']:
    for x,l,h in [(0,1,1),(0,2,1),(0,'-Inf',1),(0,0,'Inf'),('NaN',0,1),('Inf',0,1),(0,'NaN',1)]:add(routine,x,l,h,error=True)
 for x in [0,1,-.1,1.1]:add('inverse_bounded_transform',x,0,1,error=True)
 # No interior floating-point value exists between these adjacent endpoints.
 add('bounded_transform',0,1,math.nextafter(1,math.inf),error=True)
 write('estimation_transforms.csv',['routine','value','lower','upper','expected'],cases)
 objectives=[]
 def objective(name,names,terms,weights=None,error=False):
    raw=[dec(x) for x in terms];w=[D(1)]*len(raw) if weights is None else [dec(x) for x in weights]
    if error:weighted=total='error'
    else:
        weighted=[D(0) if b==0 else a*b for a,b in zip(raw,w)]
        total=D('Infinity') if any(x==D('Infinity') for x in weighted) else sum(weighted)
        if total>D.from_float(float.fromhex('0x1.fffffffffffffp+1023')):total=D('Infinity')
    objectives.append([name,names,raw,'default' if weights is None else w,weighted,total])
 objective('unit',['survey','ages'],[1.25,2.5])
 objective('signed',['index','ages','prior'],[-2,5,-1],[2,.5,1])
 objective('disabled',['survey','ages'],['Inf',2],[0,1])
 objective('impossible',['survey','ages'],['Inf',2])
 objective('negative_density',['survey'],[-10])
 objective('zero',['survey','ages'],['Inf',-3],[0,0])
 objective('cancellation',['a','b','c'],[1e308,1,-1e308])
 objective('overflow_total',['a','b'],[1e308,1e308])
 objective('tiny',['a','b'],[float('5e-324'),float('5e-324')])
 objective('weighted',['a','b','c'],[1,2,3],[.5,2,0])
 for name,names,terms,weights in [('empty',[],[],None),('duplicate',['a','a'],[1,2],None),('empty_name',['','a'],[1,2],None),('mismatch',['a'],[1,2],None),('bad_weight_count',['a','b'],[1,2],[1]),('empty_weights',['a'],[1],[]),('negative_weight',['a'],[1],[-1]),('inf_weight',['a'],[1],['Inf']),('nan_weight',['a'],[1],['NaN']),('nan_term',['a'],['NaN'],None),('negative_inf',['a'],['-Inf'],None),('disabled_nan',['a'],['NaN'],[0]),('disabled_negative_inf',['a'],['-Inf'],[0]),('product_overflow',['a'],[1e308],[2]),('negative_product_overflow',['a'],[-1e308],[2]),('negative_total_overflow',['a','b'],[-1e308,-1e308],None)]:objective(name,names,terms,weights,error=True)
 write('estimation_objectives.csv',['case','names','contributions','weights','expected_weighted','expected_total'],objectives)
 # Noiseless synthetic MLE: ages 2,4; selectivity slope log(3), midpoint 3 -> true p=(.25,.75); symmetric 10% ageing error -> (.3,.7).
 q=D('.02');midpoint=D(3);observed=q*100*D('-.1').exp()
 write('estimation_recovery.csv',['catchability','midpoint','observed_index','sd','count_1','count_2'],[[q,midpoint,observed,D('.1'),60,140]])
 print(len(cases),'transform cases;',len(objectives),'objective cases; one synthetic recovery model')
