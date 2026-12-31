"""Independent Decimal observation/likelihood references and shared simulation draws."""
import csv
import math
import random
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
PI=D('3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679')


def dec(x):return D(str(x))


def encode(value):
    if isinstance(value,(list,tuple)):return '~' if not value else '|'.join(encode(x) for x in value)
    if isinstance(value,D):
        converted=float(value)
        if math.isinf(converted):return '-Inf' if value<0 else 'Inf'
        if value!=0 and converted==0:return '0'
        return format(value,'.35g')
    return str(value)


def write(name,header,rows):
    with (ROOT/'tests/fixtures'/name).open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n');writer.writerow(header);writer.writerows(rows)


with localcontext() as context:
    context.prec=750
    half=(2*PI).ln()/2
    scalar=[]
    normal_cases=[(0,0,1),(1,0,2),(-1,0,2),(0,0,'.01'),('-1e308','1e308','1e308'),
                  ('1e308','-1e308',1),('-1e308','1e308',1),(1,1,D.from_float(float('1e-320')))]
    for args in normal_cases:
        x,mu,sd=map(dec,args);z=(x-mu)/sd
        for name,value in [('normal_residual',z),('normal_nll',sd.ln()+half+z*z/2)]:
            scalar.append([name,*[encode(v) for v in args],'~',encode(value)])
    log_cases=[(10,10,'.2'),(1,2,'.5'),('1e-308','1e308',1),(1,1,'1e308')]
    log_cases.append((10*(-D('.02')).exp(),10,'.2'))
    for args in log_cases:
        x,pred,sd=map(dec,args)
        for mode in ('mean','median'):
            mu=pred.ln()-(sd*sd/2 if mode=='mean' else 0)
            z=(x.ln()-mu)/sd
            scalar.append(['lognormal_residual',*[encode(v) for v in args],mode,encode(z)])
            scalar.append(['lognormal_nll',*[encode(v) for v in args],mode,encode(x.ln()+sd.ln()+half+z*z/2)])
    for name in ('normal_residual','normal_nll','lognormal_residual','lognormal_nll'):
        islog=name.startswith('lognormal');base=[1,1,1]
        for i in range(3):
            for value in ('NaN','Inf'):
                args=base[:];args[i]=value;scalar.append([name,*args,'mean' if islog else '~','error'])
        for sd in (0,-1):scalar.append([name,1,1,sd,'mean' if islog else '~','error'])
        if islog:
            scalar.extend([[name,0,1,1,'mean','error'],[name,1,0,1,'mean','error'],[name,1,1,1,'bad','error']])
    write('observations_scalar.csv',['routine','observed','expected','spread','parameterization','expected_value'],scalar)
    surveys=[
        ('numbers_mid',[100,50,0],[D(2).ln(),D(4).ln(),0],['.5',1,2],[1,2,3],'.5',2,'numbers'),
        ('biomass_mid',[100,50,0],[D(2).ln(),D(4).ln(),0],['.5',1,2],[1,2,3],'.5','.1','biomass'),
        ('start',[100,50],[1,2],[1,1],[1,2],0,'.2','biomass'),
        ('end',[100,50],[D(2).ln(),D(4).ln()],[1,1],[1,2],1,1,'numbers'),
        ('zero_q',[100],[1],[1],[2],'.5',0,'numbers'),
        ('zero_selectivity',[100],[1],[0],[2],'.5',1,'numbers'),
        ('zero_weights',[100],[1],[1],[0],'.5',1,'biomass'),
        ('zero_abundance',[0],[1],[1],[2],'.5',1,'numbers'),
        ('large_scaled',['1e308'],[0],['1e-308'],[1],0,1,'numbers'),
        ('rescued_biomass',['1e-308'],[1000],[1],['1e308'],1,'1e308','biomass'),
        ('raw_selectivity',[10],[0],[2],[3],'.5','.1','numbers')]
    inputs=[];outputs=[]
    for name,n,z,s,w,t,q,kind in surveys:
        n=list(map(dec,n));z=list(map(dec,z));s=list(map(dec,s));w=list(map(dec,w));t=dec(t);q=dec(q)
        at_time=[n[a]*(-z[a]*t).exp() for a in range(len(n))];vulnerable=[x*sel for x,sel in zip(at_time,s)]
        index=[q*x*(weight if kind=='biomass' else 1) for x,weight in zip(vulnerable,w)]
        inputs.append([name,encode(n),encode(z),encode(s),encode(w),encode(t),encode(q),kind])
        fields={'survey_time':t,'catchability':q,'index_type':kind,'numbers_at_survey':at_time,
                'vulnerable_numbers_at_age':vulnerable,'index_at_age':index,'expected_index':sum(index)}
        for field,value in fields.items():outputs.append([name,field,encode(value)])
    write('survey_cases.csv',['case','numbers','total','selectivity','weights','survey_time','catchability','index_type'],inputs)
    write('survey_expected.csv',['case','field','expected'],outputs)
    compositions=[]
    for values in ([1,2,1],[0,5,0],['1e308','1e308',0],['1e-320','1e-320'],['1e-308','1e308']):
        v=list(map(dec,values));compositions.append([encode(v),encode([x/sum(v) for x in v])])
    for values in ([],[0,0],[-1,1],['NaN',1],['Inf',1]):compositions.append([encode(values),'error'])
    write('age_composition_cases.csv',['values','expected'],compositions)
    cases=[
        ('balanced',[5,5],['.5','.5'],True),('off_center',[4,6],['.5','.5'],True),
        ('three_cells',[2,3,5],['.2','.3','.5'],True),('one_each',[1,1,1],[D(1)/3]*3,True),
        ('empty_sample',[0,0],[1,0],False),('boundary_match',[10,0],[1,0],True),
        ('impossible',[0,10],[1,0],True),('zero_count_bin',[0,5,5],[0,'.5','.5'],True),
        ('near_unit',[5,5],['.5','.5000000000005'],True),
        ('large_central',[500000000000,500000000000],['.5','.5'],True),
        ('maximum_single',[9007199254740991],[1],True),
        ('tiny_probability',[9007199254740991,0],[1,'1e-308'],False)]
    multi_inputs=[];multi_outputs=[]
    for name,counts,probs,diagnostics in cases:
        counts=list(map(dec,counts));raw=list(map(dec,probs));p=[x/sum(raw) for x in raw];n=sum(counts)
        if n==0:nll=D(0)
        elif any(c>0 and pi==0 for c,pi in zip(counts,p)):nll='Inf'
        elif sum(c>0 for c in counts)==1:
            i=next(i for i,c in enumerate(counts) if c>0);nll=-n*p[i].ln()
        elif name=='large_central':
            m=n/2;nll=(PI*m).ln()/2+1/(8*m)-1/(192*m**3)
        else:
            logprob=D(math.factorial(int(n))).ln()-sum(D(math.factorial(int(c))).ln() for c in counts)
            logprob+=sum(c*pi.ln() for c,pi in zip(counts,p) if c>0);nll=-logprob
        multi_inputs.append([name,encode(counts),encode(raw),encode(nll),'yes' if diagnostics else 'no'])
        if diagnostics:
            expected=[n*x for x in p];differences=[c-e for c,e in zip(counts,expected)]
            def residual(d,v):return D(0) if v==0 and d==0 else ('-Inf' if d<0 else 'Inf') if v==0 else d/v.sqrt()
            fields={'sample_size':n,'probabilities':p,'observed_proportions':[c/n for c in counts],
                    'expected_counts':expected,'raw_residuals':differences,
                    'pearson_residuals':[residual(d,e) for d,e in zip(differences,expected)],
                    'standardized_residuals':[residual(d,e*(1-pi)) for d,e,pi in zip(differences,expected,p)]}
            for field,value in fields.items():multi_outputs.append([name,field,encode(value)])
    invalid=[([],[]),([1],['NaN']),([1],['Inf']),([-1,2],['.5','.5']),(['.5','.5'],['.5','.5']),
             ([1,2],['.5']),([1,2],['.2','.3']),([1,2],[-1,2]),([1,2],[1,1]),([1,2],['.5','.500000000002']),
             ([9007199254740992],[1]),([9007199254740991,1],['.5','.5'])]
    for i,(counts,p) in enumerate(invalid):multi_inputs.append([f'invalid_{i}',encode(counts),encode(p),'error','error'])
    write('multinomial_cases.csv',['case','counts','probabilities','expected_nll','diagnostics'],multi_inputs)
    write('multinomial_expected.csv',['case','field','expected'],multi_outputs)

# Persist common innovations so native examples have identical synthetic observations.
rng=random.Random(20261229)
with (ROOT/'examples/data/observation_draws.csv').open('w',newline='') as stream:
    writer=csv.writer(stream,lineterminator='\n');writer.writerow(['year','normal_z','lognormal_z','uniforms'])
    for year in range(5):
        z1,z2=rng.gauss(0,1),rng.gauss(0,1);uniforms=[rng.random() for _ in range(200)]
        writer.writerow([year,repr(z1),repr(z2),'|'.join(repr(x) for x in uniforms)])
print(f'{len(scalar)} scalar cases; {len(surveys)} surveys / {len(outputs)} fields; {len(compositions)} compositions; {len(multi_inputs)} multinomial cases / {len(multi_outputs)} residual fields')
