"""Independent high-precision population fixtures; no CSTAR imports.

Scalar catch cases use 750 digits to resolve 1-exp(-Z*dt) at tiny exposure.
Structured annual scenarios use 100 digits and direct accounting equations.
"""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
VALID=[];INVALID=[]


def decimal(x): return D(str(x))


def survival_fraction(z,dt):
    exposure=z*dt
    return D(0) if exposure > 2500 else (-exposure).exp()


def catch(n,f,z,dt):
    if n == 0 or f == 0 or dt == 0: return D(0)
    return n*f/z*(1-survival_fraction(z,dt))


def add(name,*args):
    with localcontext() as context:
        context.prec=750
        v=list(map(decimal,args))
        if name=='survivors_at_time': expected=v[0]*survival_fraction(v[1],v[2])
        elif name=='baranov_catch_numbers': expected=catch(*v)
        else: expected=catch(v[0],v[2],v[3],v[4])*v[1]
    VALID.append((name,args,expected))


def bad(name,*args): INVALID.append((name,args,'error'))


for n in (0,1,100):
    for dt in (0,'.1',1,10):
        for z in (0,'.5',1): add('survivors_at_time',n,z,dt)
        for f,z in ((0,0),('.2','.5'),(1,1)):
            add('baranov_catch_numbers',n,f,z,dt)
            for w in (0,2): add('baranov_catch_biomass',n,w,f,z,dt)
add('survivors_at_time','1e308',1000,1)
add('survivors_at_time','1e308','1e308','1e308')
add('baranov_catch_numbers','1e308','1e-308','1e308',1)
add('baranov_catch_numbers','1e308','1e-308','1e-308','1e-308')
add('baranov_catch_numbers',100,'1e-12','1e-12',1)
add('baranov_catch_biomass','1e-308','1e308','1e-308',1,1)
add('baranov_catch_biomass','1e308','1e308',0,0,0)
add('baranov_catch_biomass','1e308','1e-308',1,1,1)
with localcontext() as context:
    context.prec=100
    ln2=D(2).ln()
    add('survivors_at_time',100,ln2,1)
    add('baranov_catch_numbers',100,ln2,ln2,1)
    add('baranov_catch_biomass',100,2,ln2,ln2,1)
for name,args in [('survivors_at_time',(100,1,1)),('baranov_catch_numbers',(100,'.2','.5',1)),
                  ('baranov_catch_biomass',(100,2,'.2','.5',1))]:
    for i in range(len(args)):
        for value in (-1,'NaN','Inf'):
            values=list(args);values[i]=value;bad(name,*values)
bad('baranov_catch_numbers',100,1,0,1)
bad('baranov_catch_numbers',100,2,1,1)
bad('baranov_catch_biomass',100,2,1,0,1)
bad('baranov_catch_biomass','1e308','1e308',1,1,1)


def formatted(value):
    if isinstance(value,D):
        if value != 0 and float(value) == 0: return '0'
        return format(value,'.35g')
    return str(value)


def encoded(values):
    if not isinstance(values,(list,tuple)): return formatted(values)
    if not values: return '~'
    if isinstance(values[0],(list,tuple)): return ';'.join(encoded(row) for row in values)
    return '|'.join(formatted(x) for x in values)


for filename,rows in [('population.csv',VALID),('population_invalid.csv',INVALID)]:
    with (ROOT/'tests/fixtures'/filename).open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['routine']+[f'arg{i}' for i in range(1,6)]+['expected'])
        for name,args,expected in rows:
            writer.writerow([name]+[formatted(x) for x in args]+['']*(5-len(args))+[formatted(expected)])

with localcontext() as context:
    context.prec=100
    half=D(2).ln()/2;quarter=half/2
    scenarios=[
        ('unfished_plus',[100,50,25],[0,0,0],[],[1,2,3],[0,'.5',1],[10,20,30],'.5','.5',True),
        ('unfished_no_plus',[100,50,25],[0,0,0],[[0,0,0]],[1,2,3],[0,'.5',1],[10,20,30],0,1,False),
        ('two_fleets',[100,80,40],[half]*3,[[0,quarter,half],[half,quarter,0]],[1,2,4],[0,'.5',1],[10,20,30],'.5','.5',True),
        ('single_plus',[80],[half],[[half]],[2],[1],[10,10],1,1,True),
        ('single_no_plus',[80],[half],[[half]],[2],[1],[10,10],0,1,False),
        ('immature',[1,0],[0,'.2'],[['.3','.4']],[0,10],[0,0],[0,0],'.3','.4',True),
        ('zero_population',[0,0],[1,1],[[1,0],[0,1]],[1,2],[1,1],[0,0],'.5',1,True),
        ('no_females',[10,20],['.1','.1'],[],[2,3],[1,1],[1,1],'.75',0,True),
    ]
    input_rows=[];output_rows=[]
    for name,natural_n,m,fishing,w,mat,recs,t,ff,plus in scenarios:
        n=list(map(decimal,natural_n));m=list(map(decimal,m));fishing=[list(map(decimal,row)) for row in fishing]
        w=list(map(decimal,w));mat=list(map(decimal,mat));recs=list(map(decimal,recs));t=decimal(t);ff=decimal(ff)
        input_rows.append([name,encoded(n),encoded(m),encoded(fishing),encoded(w),encoded(mat),encoded(recs),t,ff,int(plus)])
        history=[n[:]]
        for year,recruitment in enumerate(recs):
            z=[m[a]+sum(row[a] for row in fishing) for a in range(len(n))]
            survivors=[number*survival_fraction(rate,D(1)) for number,rate in zip(n,z)]
            natural_deaths=[catch(number,natural,rate,D(1)) for number,natural,rate in zip(n,m,z)]
            catches=[[catch(n[a],row[a],z[a],D(1)) for a in range(len(n))] for row in fishing]
            biomass=[[row[a]*w[a] for a in range(len(n))] for row in catches]
            next_n=[recruitment]+survivors[:-1]
            if plus: next_n[-1] += survivors[-1]
            fields={'numbers_at_start':n[:],'total_mortality':z,'survivors':survivors,'natural_deaths':natural_deaths,
                    'catch_numbers':catches,'catch_biomass':biomass,'total_catch_numbers':sum(sum(row) for row in catches),
                    'total_catch_biomass':sum(sum(row) for row in biomass),'biomass_start':sum(number*weight for number,weight in zip(n,w)),
                    'spawning_biomass':sum(n[a]*w[a]*mat[a]*ff*survival_fraction(z[a],t) for a in range(len(n))),
                    'terminal_outflow':D(0) if plus else survivors[-1],'numbers_next':next_n[:],'recruitment':recruitment}
            for field,value in fields.items(): output_rows.append([name,year,field,encoded(value)])
            n=next_n;history.append(n[:])
        output_rows.append([name,-1,'numbers',encoded(history)])
    with (ROOT/'tests/fixtures/population_scenarios.csv').open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['case','numbers','natural','fishing','weights','maturity','recruitments','spawn_time','female_fraction','plus_group'])
        writer.writerows(input_rows)
    with (ROOT/'tests/fixtures/population_expected.csv').open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n');writer.writerow(['case','year','field','expected']);writer.writerows(output_rows)
print(f'{len(VALID)} scalar reference, {len(INVALID)} scalar rejection, {len(scenarios)} projection scenarios, {len(output_rows)} output checks')
