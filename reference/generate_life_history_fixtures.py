"""Generate independent high-precision fixtures using Decimal, not CSTAR code."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import csv

root = Path(__file__).resolve().parents[1]
valid=[]
invalid=[]
def add(name,args,expected): valid.append((name,args,expected))
def bad(name,*args): invalid.append((name,args,'error'))
with localcontext() as ctx:
 ctx.prec=70
 exp=lambda x:D(str(x)).exp()
 ln=lambda x:D(str(x)).ln()
 def normal_cdf(z):
  # Integrate the Taylor series of exp(-t^2/2) at 70 decimal digits.
  # This intentionally does not call any production normal CDF implementation.
  z=D(str(z))
  term=total=z
  n=0
  while abs(term) > D('1e-65'):
   term *= -z*z*D(2*n+1)/(D(2*(n+1))*D(2*n+3))
   total += term
   n += 1
  pi=D('3.141592653589793238462643383279502884197169399375105820974944592307816406')
  return D('.5')+total/(2*pi).sqrt()
 add('von_bertalanffy_update',[100,0,25,10],25)
 add('von_bertalanffy_update',[100,1,25,0],25)
 add('von_bertalanffy_update',[100,ln(2),20,1],60)
 add('von_bertalanffy_update',[100,1,100,1000],100)
 add('von_bertalanffy_update',[100,1,0,1000],100)
 add('von_bertalanffy_age',[100,ln(2),-1,50],0)
 add('von_bertalanffy_age',[100,ln(2),0,75],2)
 add('von_bertalanffy_age',[100,1,-2,0],-2)
 add('von_bertalanffy_rate',[100,ln(2),0,1],50*ln(2))
 add('von_bertalanffy_rate',[100,0,0,100],0)
 add('von_bertalanffy_rate',[100,1,0,1000],0)
 add('gompertz_growth',[100,1,0,0],100/exp(1))
 add('gompertz_growth',[100,0,1,100],100/exp(1))
 add('gompertz_growth',[100,1,0,-1000],0)
 add('gompertz_growth',[100,1,0,1000],100)
 add('logistic_growth',[100,1,0,0],50)
 add('logistic_growth',[100,ln(3),0,1],75)
 add('logistic_growth',[100,0,1,100],50)
 add('logistic_growth',[100,1,0,-1000],0)
 add('logistic_growth',[100,1,0,1000],100)
 add('richards_growth',[100,1,0,1,0],50)
 add('richards_growth',[100,1,0,2,0],100/D(3).sqrt())
 add('richards_growth',[100,0,0,2,100],100/D(3).sqrt())
 add('richards_growth',[100,1,0,1,-1000],0)
 add('richards_growth',[100,1,0,1,1000],100)
 for a in [0,1]:
  for b in [0,1,-1,2]:
   add('schnute_growth',[10,20,0,2,a,b,0],10)
   add('schnute_growth',[10,20,0,2,a,b,2],20)
 # All zero-parameter limit combinations, evaluated independently.
 add('schnute_growth',[10,20,0,2,0,1,1],15)
 add('schnute_growth',[10,20,0,2,0,0,1],D(200).sqrt())
 add('schnute_growth',[10,20,0,2,0,-1,1],D(40)/3)
 add('schnute_growth',[10,20,0,2,0,2,1],D(250).sqrt())
 f=(1-exp(-1))/(1-exp(-2))
 add('schnute_growth',[10,20,0,2,1,1,1],10+10*f)
 add('schnute_growth',[10,20,0,2,1,0,1],(ln(10)+f*ln(2)).exp())
 add('schnute_growth',[10,20,0,2,1,-1,1],1/((1-f)/10+f/20))
 add('schnute_growth',[10,20,0,2,1,2,1],(100+300*f).sqrt())
 add('schnute_growth',[10,20,0,2,0,D('1e-12'),1],(ln(10)+((1+((D('1e-12')*ln(2)).exp()-1)/2).ln()/D('1e-12'))).exp())
 for name in ['length_weight','allometric_fecundity']:
  add(name,[10,D('.01'),3],10)
  add(name,[0,2,3],0)
  add(name,[4,2,D('.5')],4)
 add('weight_length',[10,D('.01'),3],10)
 add('weight_length',[0,2,3],0)
 add('weight_length',[4,2,D('.5')],4)
 add('maturity_logistic',[5,5,2],D('.5'))
 add('maturity_logistic',[6,5,ln(19)],D('.95'))
 add('maturity_logistic',[-1000,0,1],0)
 add('maturity_logistic',[1000,0,1],1)
 add('maturity_logistic95',[5,5,10],D('.5'))
 add('maturity_logistic95',[10,5,10],D('.95'))
 add('maturity_logistic95',[0,5,10],D('.05'))
 for x,out in [(4,0),(5,1),(6,1)]: add('maturity_knife_edge',[x,5],out)
 add('mortality_then_tmax',[1],D('4.899'))
 add('mortality_then_tmax',[20],D('4.899')*(-D('.916')*ln(20)).exp())
 add('mortality_then_growth',[1,1],D('4.118'))
 add('mortality_then_growth',[D('.2'),100],D('4.118')*(D('.73')*ln('.2')-D('.33')*ln(100)).exp())
 for m,dt in [(0,10),(1,0),(ln(2),1),(ln(2),2),(1000,1)]:
  add('survival',[m,dt],(-D(m)*D(dt)).exp() if m != 1000 else 0)
 add('mortality_from_survival',[D('.5'),1],ln(2))
 add('mortality_from_survival',[D('.25'),2],ln(2))
 add('mortality_from_survival',[1,1],0)
 add('longevity_from_mortality',[ln(2),D('.25')],2)
 # Independently integrated normal probabilities; production uses erfc/pnorm.
 add('normal_length_probability',['-Inf','Inf',10,2],1)
 add('normal_length_probability',['-Inf',10,10,2],D('.5'))
 add('normal_length_probability',[10,'Inf',10,2],D('.5'))
 add('normal_length_probability',[8,12,10,2],(2*normal_cdf(1)-1))
 add('normal_length_probability',[18,20,10,2],(normal_cdf(5)-normal_cdf(4)))
 add('normal_length_probability',[0,2,10,2],(normal_cdf(5)-normal_cdf(4)))
 add('normal_length_probability',[26,28,10,2],(normal_cdf(9)-normal_cdf(8)))
 add('lognormal_length_probability',[0,'Inf',10,1],1)
 # CV=1 implies log variance=ln(2); median=mean/sqrt(2).
 median=D(10)/D(2).sqrt()
 add('lognormal_length_probability',[0,median,10,1],D('.5'))
 add('lognormal_length_probability',[median,'Inf',10,1],D('.5'))
 add('schnute_growth',[10,20,0,2,0,'1e-320',1],D(200).sqrt())
 add('schnute_growth',[10,20,0,'1e-10','1e-320',0,'5e-11'],D(200).sqrt())
 add('richards_growth',[100,1,0,'1e-320',10],100*(-exp(-10)).exp())
 add('normal_length_probability',['-1e308','1e308','1e308','1e308'],normal_cdf(2)-D('.5'))
 add('maturity_logistic',['1e308','-1e308','1e-308'],1/(1+exp(-2)))
 add('maturity_logistic95',['-1e308','1e308','1.5e308'],1/(1+exp(4*ln(19))))
 add('logistic_growth',[100,'1e-308','-1e308','1e308'],100/(1+exp(-2)))
 add('gompertz_growth',[100,'1e-308','-1e308','1e308'],100*(-exp(-2)).exp())
 add('richards_growth',[100,'1e-308','-1e308',1,'1e308'],100/(1+exp(-2)))

bad('von_bertalanffy_update',100,-1,20,1)
bad('von_bertalanffy_update',100,1,101,1)
bad('von_bertalanffy_update',100,1,-1,1)
bad('von_bertalanffy_update',100,1,20,-1)
bad('von_bertalanffy_age',100,0,0,50)
bad('von_bertalanffy_age',100,1,0,100)
bad('von_bertalanffy_age',100,1,0,-1)
bad('von_bertalanffy_rate',100,1,0,-1)
for name in ['gompertz_growth','logistic_growth']:
 bad(name,0,1,0,1); bad(name,100,-1,0,1)
bad('richards_growth',100,1,0,0,1)
bad('richards_growth',100,1,0,-1,1)
for args in [(0,20,0,2,1,1,1),(20,10,0,2,1,1,1),(10,20,2,2,1,1,2),
             (10,20,0,2,-1,1,1),(10,20,0,2,1,1,3)]: bad('schnute_growth',*args)
for name in ['length_weight','weight_length','allometric_fecundity']:
 bad(name,-1,1,3); bad(name,1,0,3); bad(name,1,1,0); bad(name,'1e308',1,.5 if name == 'weight_length' else 2)
bad('maturity_logistic',1,1,0)
bad('maturity_logistic95',1,2,2)
bad('maturity_logistic95',1,2,1)
bad('mortality_then_tmax',0)
bad('mortality_then_growth',0,100)
bad('mortality_then_growth',1,0)
bad('survival',-1,1); bad('survival',1,-1)
for args in [(0,1),(1,0),(2,1)]: bad('mortality_from_survival',*args)
for args in [(0,.1),(1,0),(1,1)]: bad('longevity_from_mortality',*args)
for args in [(1,1,10,1),(2,1,10,1),(0,1,10,0),(0,1,-1,1)]: bad('normal_length_probability',*args)
for args in [(-1,1,10,1),(0,1,0,1),(0,1,10,0)]: bad('lognormal_length_probability',*args)
# Each scalar function must reject a non-finite model parameter.
seen=set()
for name,args,_ in list(valid):
 if name in seen: continue
 seen.add(name)
 values=list(args)
 values[2 if name in ('normal_length_probability','lognormal_length_probability') else 0]='NaN'
 bad(name,*values)

for filename,rows in [('life_history.csv',valid),('life_history_invalid.csv',invalid)]:
 with (root/'tests/fixtures'/filename).open('w',newline='') as stream:
  writer=csv.writer(stream, lineterminator="\n")
  writer.writerow(['routine']+[f'arg{i}' for i in range(1,8)]+['expected'])
  for name,args,expected in rows:
   writer.writerow([name]+[str(x) for x in args]+['']*(7-len(args))+[str(expected)])
print(f'{len(valid)} valid and {len(invalid)} invalid cases')
