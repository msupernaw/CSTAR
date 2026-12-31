"""Independent directional-derivative references for exact box first-order conditions."""
import csv
from decimal import Decimal, localcontext
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
D=Decimal
CASES=[
 ('interior_zero','0','0','-1','1','0'),
 ('interior_positive','0','3','-1','1','0'),
 ('interior_negative','0','-3','-1','1','0'),
 ('lower_optimum','0','2','0','2','0'),
 ('lower_violation','0','-2','0','2','0'),
 ('upper_optimum','1','-4','-2','1','0'),
 ('upper_violation','1','4','-2','1','0'),
 ('fixed_positive','2','9','2','2','0'),
 ('fixed_negative','2','-9','2','2','0'),
 ('mixed','0|1|2|0','2|-4|-4|0','0|-2|2|-Inf','2|1|2|Inf','0'),
 ('mixed_violation','0|1|2|0','-2|4|99|.000001','0|-2|2|-Inf','2|1|2|Inf','.00001'),
 ('unbounded','-9|2','1|-2','-Inf|-Inf','Inf|Inf','.5'),
 ('near_lower_not_active','.000000000001','2','0','1','0'),
 ('near_upper_not_active','.999999999999','-2','0','1','0'),
 ('narrow_not_fixed','.000000000001','2','0','.000000000002','0'),
 ('tolerance_equal','0','.00001','-1','1','.00001'),
 ('tolerance_above','0','.0000100001','-1','1','.00001'),
 ('tolerance_zero','0','0','-Inf','Inf','0'),
 ('large','-1e308|1e308','1e308|-1e308','-1e308|-1e308','1e308|1e308','0'),
 ('large_interior','0','-1e308','-1e308','1e308','0'),
 ('tiny','0','-1e-300','-Inf','Inf','0'),
 ('large_tolerance','0','1e308','-Inf','Inf','1e308'),
 ('signed_zero','-0','-0','0','1','0'),
 ('one_sided','0|0','1|-1','0|-Inf','Inf|0','0'),
 ('fixed_zero','0','0','0','0','0'),
]
INVALID=[
 ('empty','~','~','~','~','0'),
 ('gradient_length','0|0','1','-1|-1','1|1','0'),
 ('lower_length','0','0','~','1','0'),
 ('upper_length','0','0','-1','~','0'),
 ('below','-2','0','-1','1','0'),
 ('above','2','0','-1','1','0'),
 ('reversed','0','0','1','-1','0'),
 ('infinite_parameter','Inf','0','-Inf','Inf','0'),
 ('nan_parameter','NaN','0','-1','1','0'),
 ('infinite_gradient','0','Inf','-1','1','0'),
 ('nan_gradient','0','NaN','-1','1','0'),
 ('nan_bound','0','0','NaN','1','0'),
 ('wrong_infinite_lower','0','0','Inf','Inf','0'),
 ('wrong_infinite_upper','0','0','-Inf','-Inf','0'),
 ('negative_tolerance','0','0','-1','1','-1'),
 ('infinite_tolerance','0','0','-1','1','Inf'),
 ('nan_tolerance','0','0','-1','1','NaN'),
]
def vector(s): return [D(v.replace('Inf','Infinity')) for v in s.split('|')]
def encode(values):
 if not isinstance(values,list):values=[values]
 return '|'.join(str(v).lower() if isinstance(v,bool) else repr(float(v)) for v in values)

def main():
 expected=[];rows=[]
 with localcontext() as ctx:
  ctx.prec=800
  for name,x,g,lo,hi,tol in CASES:
   # Inputs are binary64 API values; exact Decimal derivatives of allowed unit directions.
   a,b,l,u=[[D.from_float(float(v)) for v in vector(s)] for s in (x,g,lo,hi)]
   t=D.from_float(float(tol));res=[]
   for v,d,left,right in zip(a,b,l,u):
    slopes=[]
    if v>left:slopes.append(-d)
    if v<right:slopes.append(d)
    violation=max([D(0)]+[-s for s in slopes])
    res.append(-violation if d<0 else violation)
   norm=max(map(abs,res));raw=max(map(abs,b))
   fields=dict(parameters=a,gradient=b,lower=l,upper=u,active_lower=[v==z for v,z in zip(a,l)],active_upper=[v==z for v,z in zip(a,u)],fixed=[v==z for v,z in zip(l,u)],kkt_gradient=res,gradient_inf_norm=raw,kkt_inf_norm=norm,gradient_tolerance=t,stationary=norm<=t)
   expected.extend((name,k,encode(v)) for k,v in fields.items())
   rows.append((name,x,g,lo,hi,tol,'ok'))
 for row in INVALID:rows.append((*row,'error'))
 with (ROOT/'box_gradient_cases.csv').open('w') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(['case','parameters','gradient','lower','upper','gradient_tolerance','status']);w.writerows(rows)
 with (ROOT/'box_gradient_expected.csv').open('w') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(['case','field','expected']);w.writerows(expected)
 print(f'{len(CASES)} valid cases, {len(INVALID)} domain cases, {len(expected)} expected fields')
if __name__=='__main__':main()
