"""Shared normal/binomial draws and independent reduced-model bootstrap references."""
import csv,random,math
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
B=199;SEED=20270102

def write(file,header,rows):
 with (ROOT/file).open('w') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(rows)
def invbin(n,p,u):
 mass=(1-p)**n;cdf=mass
 for k in range(n+1):
  if u<=cdf:return k
  mass*=D(n-k)/(k+1)*p/(1-p);cdf+=mass
 raise AssertionError('incomplete binomial CDF')
def atan(x):
 term=x;total=term;j=1
 while abs(term)>D('1e-90'):
  term*= -x*x;total+=term/(2*j+1);j+=1
 return total

def main():
 data=[];fits=[];summary=[];parameters=[];rng=random.Random(SEED)
 with localcontext() as ctx:
  ctx.prec=80;pi=16*atan(D(1)/5)-4*atan(D(1)/239);half=(2*pi).ln()/2
  log3=D(3).ln();mlo=D('.5')+5/(1+D(3).exp());mhi=D('.5')+5/(1+(-D(3)).exp());flo=(-D(4)).exp();fhi=D(1)
  golden=(D(5).sqrt()-1)/2
  for replicate in range(1,B+1):
   observations=[];counts=[]
   for i in range(5):
    t=D(i)/4;z=D.from_float(rng.gauss(0,1));u=D.from_float(rng.random());y=2*(-D('.2')*t).exp()+D('.1')*z;k=invbin(200,D('.3'),u)
    data.append([replicate,i+1,repr(float(z)),repr(float(u)),str(t),'.1',200,repr(float(y)),k,200-k]);observations.append((t,y));counts.append(k)
   p=D(sum(counts))/1000;r=(p-D('.1'))/D('.8');x=(9-18*r)/(10*r-1);midpoint=2+x.ln()/log3
   assert mlo<midpoint<mhi
   selection=1/(1+x)+1/(1+x/9)
   def normal_profile(mort):
    e=[(-mort*t).exp() for t,y in observations];a=sum(y*v for (t,y),v in zip(observations,e))/sum(v*v for v in e)
    return sum(((y-a*v)/D('.1'))**2/2 for (t,y),v in zip(observations,e)),a
   a,b=flo,fhi;c=b-golden*(b-a);d=a+golden*(b-a);fc=normal_profile(c)[0];fd=normal_profile(d)[0]
   for _ in range(190):
    if fc<fd:b,d,fd=d,c,fc;c=b-golden*(b-a);fc=normal_profile(c)[0]
    else:a,c,fc=c,d,fd;d=a+golden*(b-a);fd=normal_profile(d)[0]
   candidate=(a+b)/2;mort=min((flo,candidate,fhi),key=lambda v:normal_profile(v)[0]);sse,amp=normal_profile(mort);q=amp/(100*selection)
   assert (-D(7)).exp()<q<(-D(1)).exp()
   # A coarse independent bracket check supplements scalar golden-section minimization.
   assert all(sse<=normal_profile(flo+(fhi-flo)*j/32)[0]+D('1e-50') for j in range(33))
   total=sse+5*(D('.1').ln()+half)
   for k in counts:total-=D(math.comb(200,k)).ln()+k*p.ln()+(200-k)*(1-p).ln()
   fits.append([replicate,repr(float(q)),repr(float(midpoint)),repr(float(mort)),repr(float(total)),int(mort==flo)])
   parameters.append((q,midpoint,mort))
  e=[(-flo*D(i)/4).exp() for i in range(5)];amp=2*sum(e)/sum(v*v for v in e)
  stress_normal=sum(((2-amp*v)/D('.1'))**2/2 for v in e)+5*(D('.1').ln()+half)
  stress_composition=-5*(D(math.comb(200,60)).ln()+60*D('.3').ln()+140*D('.7').ln())
  boundary=[[repr(float(amp/100)),3,repr(float(flo)),repr(float(stress_normal+stress_composition))]]
  alpha=(1-D.from_float(.95))/2;h=(B-1)*alpha;index=int(h);frac=h-index
  for j,point in enumerate((D('.02'),D(3),D('.2'))):
   vals=[v[j] for v in parameters];mean=sum(vals)/B;sd=(sum((v-mean)**2 for v in vals)/(B-1)).sqrt();ordered=sorted(vals)
   lo=ordered[index]*(1-frac)+ordered[index+1]*frac;hi=ordered[-1-index]*(1-frac)+ordered[-2-index]*frac
   for method in (0,1):
    lower,upper=(lo,hi) if method==0 else (2*point-hi,2*point-lo)
    summary.append([j+1,method,*[repr(float(v)) for v in (mean,mean-point,sd,sd/D(B).sqrt(),lower,upper)]])
 write('optimizer_bootstrap_bound_expected.csv',['catchability','midpoint','mortality','objective'],boundary)
 write('optimizer_bootstrap_settings.csv',['replicates','seed','catchability','midpoint','mortality','confidence','gradient_tolerance'],[[B,SEED,.02,3,.2,.95,1e-4]])
 write('optimizer_bootstrap_data.csv',['replicate','survey','normal_z','composition_uniform','time','sd','sample_size','expected_index','count_1','count_2'],data)
 write('optimizer_bootstrap_fit_expected.csv',['replicate','catchability','midpoint','mortality','objective','mortality_at_lower_bound'],fits)
 write('optimizer_bootstrap_summary_expected.csv',['parameter','method','bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper'],summary)
 print(B,'bootstrap datasets;',len(data),'survey records;',sum(row[-1] for row in fits),'mortality boundary optima')
 for row in summary:print(row)
if __name__=='__main__':main()
