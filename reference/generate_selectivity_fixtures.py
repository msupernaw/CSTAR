"""Independent 80-digit Decimal selectivity fixtures; no production imports."""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
VALID=[]
INVALID=[]
VECTORS=[]


def sigmoid(z):
    if z > 800:
        return D(1)
    if z < -800:
        return D(0)
    return 1/(1+(-z).exp())


def gaussian(x, peak, sd):
    exponent=-D('.5')*((x-peak)/sd)**2
    return D(0) if exponent < -800 else exponent.exp()


def reference(name,args):
    v=[D(str(x)) for x in args]
    if name=='selectivity_logistic':
        x,mid,slope=v
        return sigmoid(slope*(x-mid))
    if name=='selectivity_logistic95':
        x,mid,x95=v
        return sigmoid(D(19).ln()*(x-mid)/(x95-mid))
    if name=='selectivity_double_logistic':
        x,asc,asc_slope,desc,desc_slope=v
        return sigmoid(asc_slope*(x-asc))*sigmoid(desc_slope*(desc-x))
    if name=='selectivity_normal':
        return gaussian(*v)
    if name=='selectivity_double_normal':
        x,peak,left,right=v
        return gaussian(x,peak,left if x < peak else right)
    raise ValueError(name)


def add(name,*args):
    with localcontext() as context:
        context.prec=80
        expected=reference(name,args)
    VALID.append((name,args,expected))


def bad(name,*args):
    INVALID.append((name,args,'error'))


for x in (-1000,-40,-5,0,5,40,1000):
    add('selectivity_logistic',x,0,1)
    add('selectivity_logistic95',x,0,5)
    add('selectivity_double_logistic',x,-5,1,5,1)
    add('selectivity_normal',x,0,2)
    add('selectivity_double_normal',x,0,1,3)
for x in (-2,-1,0,1,2):
    add('selectivity_double_logistic',x,0,1,0,1)
add('selectivity_logistic95',5,0,5)
add('selectivity_logistic95',-5,0,5)
add('selectivity_logistic','1e308','-1e308','1e-308')
add('selectivity_logistic','-1e308','1e308','1e-308')
add('selectivity_logistic95',0,'-1e308','1e308')
add('selectivity_logistic95','1e308','-1e308','1e308')
add('selectivity_normal','-1e308','1e308','1e308')
add('selectivity_double_normal','-1e308','1e308','1e308',1)
add('selectivity_normal','1e-320',0,'1e-320')
add('selectivity_double_logistic',40,0,1,0,1)
add('selectivity_double_logistic',-40,0,1,0,1)
add('selectivity_double_logistic',0,-1,'1e308',1,'1e308')
for args in [(0,0,0),(0,0,-1)]: bad('selectivity_logistic',*args)
for args in [(0,1,1),(0,2,1)]: bad('selectivity_logistic95',*args)
for args in [(0,1,1,0,1),(0,0,0,1,1),(0,0,1,1,-1)]: bad('selectivity_double_logistic',*args)
for args in [(0,0,0),(0,0,-1)]: bad('selectivity_normal',*args)
for args in [(0,0,0,1),(0,0,1,0),(0,0,-1,1)]: bad('selectivity_double_normal',*args)
seen=set()
for name,args,_ in VALID:
    if name in seen: continue
    seen.add(name)
    for i in range(len(args)):
        for invalid in ('NaN','Inf','-Inf'):
            values=list(args);values[i]=invalid;bad(name,*values)


def table(x,knots,values,policy='constant',invalid=False):
    if invalid:
        expected='error'
    else:
        with localcontext() as context:
            context.prec=80
            xd=D(str(x)); ks=[D(str(k)) for k in knots]; vs=[D(str(v)) for v in values]
            if xd < ks[0] or xd > ks[-1]:
                expected=D(0) if policy=='zero' else vs[0] if xd < ks[0] else vs[-1]
            elif xd in ks:
                expected=vs[ks.index(xd)]
            else:
                i=next(i for i in range(len(ks)-1) if ks[i] < xd < ks[i+1])
                f=(xd-ks[i])/(ks[i+1]-ks[i])
                expected=(1-f)*vs[i]+f*vs[i+1]
    VECTORS.append(('selectivity_tabulated',x,knots,values,policy,expected))


for policy in ('constant','zero','error'):
    for x in (-1,0,'.5',1,'1.5',2,3):
        table(x,[0,1,2],[2,4,0],policy,invalid=policy=='error' and x in (-1,3))
table(0,['-1e308','1e308'],[0,1])
table('-5e307',['-1e308','1e308'],[0,1])
table('.5',[0,1],['1e308','1e308'])
table('.5',[0,1],[0,0])
for args in [(0,[],[]),(0,[0],[1]),(0,[0,1],[1]),(0,[0,0],[1,2]),
             (0,[1,0],[1,2]),(0,[0,1],[-1,2]),('NaN',[0,1],[0,1]),
             (0,[0,'Inf'],[0,1]),(0,[0,1],[0,'NaN']),(0,[0,1],[0,'Inf'])]:
    table(*args,invalid=True)
table(0,[0,1],[0,1],'linear',invalid=True)
for values in ([0,2,1],[2,2],['1e-320','2e-320'],['1e308',0,'1e-308']):
    with localcontext() as context:
        context.prec=80
        v=[D(str(x)) for x in values]; expected=[x/max(v) for x in v]
    VECTORS.append(('normalize_selectivity','',[],values,'',expected))
for values in ([],[0,0],[-1,2],['NaN',1],['Inf',1]):
    VECTORS.append(('normalize_selectivity','',[],values,'','error'))


def formatted(value):
    # Export true double underflow as zero; Julia rejects out-of-range decimals.
    if isinstance(value,D) and value != 0 and float(value) == 0:
        return '0'
    return format(value,'.35g') if isinstance(value,D) else str(value)


def joined(values):
    return '|'.join(formatted(x) for x in values)


for filename,rows in [('selectivity.csv',VALID),('selectivity_invalid.csv',INVALID)]:
    with (ROOT/'tests/fixtures'/filename).open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['routine']+[f'arg{i}' for i in range(1,6)]+['expected'])
        for name,args,expected in rows:
            writer.writerow([name]+[str(x) for x in args]+['']*(5-len(args))+[formatted(expected)])
with (ROOT/'tests/fixtures/selectivity_vectors.csv').open('w',newline='') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(['routine','x','knots','values','extrapolation','expected'])
    for name,x,knots,values,policy,expected in VECTORS:
        writer.writerow([name,x,joined(knots),joined(values),policy,joined(expected) if isinstance(expected,list) else formatted(expected)])
print(f'{len(VALID)} scalar reference, {len(INVALID)} scalar rejection, {len(VECTORS)} vector cases')
