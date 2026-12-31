"""Independent Decimal conditional probabilities, matrix products and Gaussian series."""
import csv
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
PI=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647')
def enc(x):
    if isinstance(x,(list,tuple)):
        return '~' if not x else (';' if isinstance(x[0],(list,tuple)) else '|').join(enc(y) for y in x)
    if isinstance(x,D):
        if x.is_infinite():return 'Inf' if x>0 else '-Inf'
        return format(x,'.35g') if float(x)!=0 else '0'
    return str(x)
def vector(v):return [D(str(x)) for x in v]
def matrix(m):return [vector(r) for r in m]
def normalized(m):return [[p/sum(row) for p in row] for row in m]
def mapped(v,m):return [sum(x*row[j] for x,row in zip(v,m)) for j in range(len(m[0]))]
def cdf(z):
    if z>=40:return D(1)
    if z<=-40:return D(0)
    term=z;total=z
    for k in range(1,10000):
        term*= -z*z/(2*k);change=term/(2*k+1);total+=change
        if abs(change)<D('1e-115'):break
    return D('.5')+total/(2*PI).sqrt()
with localcontext() as ctx:
 ctx.prec=120
 cases=[]
 def add(name,routine,values='~',first='~',second='~',means='~',sds='~',edges='~',error=False):
    if error:expected='error'
    elif routine=='validate_ageing_error':expected=normalized(matrix(first))
    elif routine=='ageing_error_normal':
        ms,ss,es=vector(means),vector(sds),vector(edges);expected=[]
        for mu,sd in zip(ms,ss):
            expected.append([D(int(lo<=mu<hi)) if sd==0 else cdf((hi-mu)/sd)-cdf((lo-mu)/sd) for lo,hi in zip(es,es[1:])])
        expected=normalized(expected)
    elif routine=='compose_ageing_error':
        a,b=normalized(matrix(first)),normalized(matrix(second));expected=normalized([mapped(row,b) for row in a])
    else:
        v=vector(values);m=normalized(matrix(first))
        if routine=='observed_age_composition':v=[x/sum(v) for x in v]
        expected=mapped(v,m)
    cases.append([name,routine,values,first,second,means,sds,edges,expected])
 I=[[1,0,0],[0,1,0],[0,0,1]];E=[[.8,.2,0],[.1,.8,.1],[0,.3,.7]];B=[[1,0],[1,0],[0,1]]
 for name,m in [('identity',I),('asymmetric',E),('plus_group',B),('roundoff',[[D('.4'),D('.6000000000001')],[.5,.5]]),('single_bin',[[1],[1],[1]]),('tiny',[[1,D('1e-308')]])]:
    add('validate_'+name,'validate_ageing_error',first=m)
 for name,v,m in [('identity',[100,50,20],I),('asymmetric',[100,50,20],E),('plus_group',[100,50,20],B),('zero',[0,0,0],E),('large',[D('1e308'),D('1e308')],[[1,0],[0,1]]),('scaling',[D('1e308'),D('1e-308')],[[D('1e-308'),1],[1,0]]),('tiny',[D('1e-308'),D('2e-308')],[[.25,.75],[.5,.5]]),('zero_column',[2,3],[[.2,.8,0],[.4,.6,0]])]:
    add('apply_'+name,'apply_ageing_error',v,m)
    if any(v):add('composition_'+name,'observed_age_composition',v,m)
 for name,a,b in [('identity',I,E),('aggregate',E,B),('single',[[.2,.8]],[[.9,.1],[.3,.7]]),('roundoff',[[.4,D('.6000000000001')]],[[.2,.8],[.7,.3]])]:add('compose_'+name,'compose_ageing_error',first=a,second=b)
 for name,ms,ss,es in [('ordinary',[1,2,3],[.5,.5,1],['-Inf',1.5,2.5,'Inf']),('zero_sd',[1,1.5,2.5],[0,0,0],['-Inf',1.5,2.5,'Inf']),('signed',[-2,0,2],[1,1,1],['-Inf',-1,1,'Inf']),('tails',[0],[1],['-Inf',8,9,'Inf']),('one_bin',[-2,3],[0,1],['-Inf','Inf']),('extreme',[-D('1e308'),D('1e308')],[D('1e308'),D('1e308')],['-Inf',0,'Inf']),('mixed',[1,2,3],[0,1,0],['-Inf',1.5,2.5,'Inf'])]:add('normal_'+name,'ageing_error_normal',means=ms,sds=ss,edges=es)
 bad_matrices=[[],[[]],[[.2,.3]],[[0,0]],[[1.1,-.1]],[[1.0000000000001]],[[1,0],[1]],[[1,'NaN']],[[1,'Inf']]]
 for i,m in enumerate(bad_matrices):
    for routine in ['validate_ageing_error','apply_ageing_error','observed_age_composition','compose_ageing_error']:
        add('bad_matrix_'+routine+str(i),routine,values=[1],first=m,second=[[1]],error=True)
 for name,v,m in [('empty',[],[[1]]),('mismatch',[1,2],[[1]]),('negative',[-1],[[1]]),('nonfinite',['Inf'],[[1]])]:
    for routine in ['apply_ageing_error','observed_age_composition']:add(name+routine,routine,v,m,error=True)
 add('zero_composition','observed_age_composition',[0,0],[[.5,.5],[.2,.8]],error=True)
 add('overflow_apply','apply_ageing_error',[D('1e308'),D('1e308')],[[1],[1]],error=True)
 add('compose_dimension','compose_ageing_error',first=[[.5,.5]],second=[[1]],error=True)
 for name,ms,ss,es in [('empty',[],[],['-Inf','Inf']),('mismatch',[1,2],[1],['-Inf','Inf']),('negative_sd',[1],[-1],['-Inf','Inf']),('nan_mean',['NaN'],[1],['-Inf','Inf']),('inf_sd',[1],['Inf'],['-Inf','Inf']),('finite_tail',[1],[1],[0,1,'Inf']),('duplicate',[1],[1],['-Inf',1,1,'Inf']),('descending',[1],[1],['-Inf',2,1,'Inf']),('nan_edge',[1],[1],['-Inf','NaN','Inf']),('internal_inf',[1],[1],['-Inf','Inf','Inf']),('few_edges',[1],[1],['-Inf'])]:add('bad_normal_'+name,'ageing_error_normal',means=ms,sds=ss,edges=es,error=True)
 with (ROOT/'tests/fixtures/ageing_error.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(['case','routine','values','first','second','means','sds','edges','expected']);w.writerows([[enc(x) for x in row] for row in cases])
 print(len(cases),'ageing-error cases;',sum(row[-1]=='error' for row in cases),'rejections')
