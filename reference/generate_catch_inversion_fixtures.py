"""Independent 750-digit Decimal catch equations and analytic/constructed roots."""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]


def dec(x): return D(str(x))


def encode(value):
    if isinstance(value,(list,tuple)):
        if not value: return '~'
        return (';' if isinstance(value[0],(list,tuple)) else '|').join(encode(x) for x in value)
    if isinstance(value,D):
        if value != 0 and float(value) == 0: return '0'
        return format(value,'.35g')
    return str(value)


def write(name,header,rows):
    with (ROOT/'tests/fixtures'/name).open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n');writer.writerow(header);writer.writerows(rows)


def survival(z,t): return D(0) if z*t > 2500 else (-z*t).exp()


def forward(n,m,s,shares,w,f,dt):
    n=list(map(dec,n));m=list(map(dec,m));s=[list(map(dec,row)) for row in s]
    shares=list(map(dec,shares));w=list(map(dec,w));f=dec(f);dt=dec(dt)
    fishing=[[f*share*x for x in row] for share,row in zip(shares,s)]
    z=[m[a]+sum(row[a] for row in fishing) for a in range(len(n))]
    def death(a,rate): return D(0) if rate == 0 or dt == 0 else n[a]*rate/z[a]*(1-survival(z[a],dt))
    counts=[[death(a,row[a]) for a in range(len(n))] for row in fishing]
    biomass=[[row[a]*w[a] for a in range(len(n))] for row in counts]
    return {'fishing_level':f,'dt':dt,'numbers_at_start':n,'fishing_mortality':fishing,'total_mortality':z,
            'survivors':[n[a]*survival(z[a],dt) for a in range(len(n))],
            'natural_deaths':[death(a,m[a]) for a in range(len(n))],
            'catch_numbers':counts,'catch_biomass':biomass,'fleet_catch_numbers':[sum(row) for row in counts],
            'fleet_catch_biomass':[sum(row) for row in biomass],'total_catch_numbers':sum(sum(row) for row in counts),
            'total_catch_biomass':sum(sum(row) for row in biomass)}


with localcontext() as context:
    context.prec=750
    cases=[
        ('zero_fishing',[100],[0],[[1]],[1],[2],0,1),
        ('single_zero_M',[100],[0],[[1]],[1],[2],'.4',1),
        ('single_M',[100],['.2'],[[1]],[1],[2],'.37',1),
        ('multi',[100,80,40],['.2','.3',0],[[0,'.5',1],['.2',1,'.5']],['.6','.4'],[1,2,4],'.5','.75'),
        ('raw_and_unselected',[50,200],['.1','.1'],[[1,0],[2,0]],['.2','.8'],[2,3],'.3',2),
        ('zero_population',[0,0],['.2','.2'],[[1,1]], [1],[1,2],1,1),
        ('zero_time',[100],['.2'],[[1]],[1],[2],1,0),
        ('zero_selectivity',[100],['.2'],[[0]],[1],[2],1,1),
        ('zero_weights',[100],['.2'],[[1]],[1],[0],1,1),
        ('zero_active_share',[100,200],['.1','.2'],[[0,0],[1,1]],[1,0],[1,2],1,1),
        ('tiny_exposure',['1e308'],[0],[[1]],[1],['1e-308'],'1e-308','1e-308'),
        ('weighted_tiny_catch',['1e-308'],[1],[[1]],[1],['1e308'],'1e-308',1),
    ]
    inputs=[];expected=[]
    for name,n,m,s,shares,w,f,dt in cases:
        inputs.append([name,encode(n),encode(m),encode(s),encode(shares),encode(w),f,dt])
        for field,value in forward(n,m,s,shares,w,f,dt).items(): expected.append([name,field,encode(value)])
    write('catch_forward_cases.csv',['case','numbers','natural','selectivity','shares','weights','fishing_level','dt'],inputs)
    write('catch_forward_expected.csv',['case','field','expected'],expected)
    curve_inputs=[];curve_expected=[]
    for name,n,m,s,shares,w,_,dt in cases[:5]:
        levels=[0,'.1','.5',1,'.1']
        curve_inputs.append([name,encode(n),encode(m),encode(s),encode(shares),encode(w),encode(levels),dt])
        values=[forward(n,m,s,shares,w,f,dt) for f in levels]
        fields={'fishing_levels':list(map(dec,levels)),
                'total_catch_numbers':[v['total_catch_numbers'] for v in values],
                'total_catch_biomass':[v['total_catch_biomass'] for v in values],
                'fleet_catch_numbers':[v['fleet_catch_numbers'] for v in values],
                'fleet_catch_biomass':[v['fleet_catch_biomass'] for v in values]}
        for field,value in fields.items(): curve_expected.append([name,field,encode(value)])
    write('catch_curve_cases.csv',['case','numbers','natural','selectivity','shares','weights','levels','dt'],curve_inputs)
    write('catch_curve_expected.csv',['case','field','expected'],curve_expected)
    targets=[]
    def target(name,n,m,s,shares,w,t,type,lo,hi,dt,status,f,iterations=-1,atol='1e-8',rtol='1e-10',ftol='1e-12',maxit=200):
        achieved=forward(n,m,s,shares,w,f,dt)['total_catch_numbers' if type=='numbers' else 'total_catch_biomass']
        targets.append([name,encode(n),encode(m),encode(s),encode(shares),encode(w),encode(dec(t)),type,lo,hi,dt,
                        atol,rtol,ftol,maxit,status,encode(dec(f)),encode(achieved),iterations])
    base=([100],[0],[[1]],[1],[2])
    target('analytic_numbers',*base,50,'numbers',0,2,1,'converged',D(2).ln())
    target('analytic_biomass',*base,100,'biomass',0,2,1,'converged',D(2).ln())
    _,n,m,s,shares,w,_,dt=cases[2]
    value=forward(n,m,s,shares,w,1,dt)['total_catch_numbers']
    target('natural_mortality_midpoint',n,m,s,shares,w,value,'numbers',0,2,dt,'converged',1,1)
    _,n,m,s,shares,w,_,dt=cases[3]
    value=forward(n,m,s,shares,w,'.5',dt)['total_catch_biomass']
    target('multi_biomass_midpoint',n,m,s,shares,w,value,'biomass',0,1,dt,'converged','.5',1)
    target('lower_endpoint',*base,0,'numbers',0,2,1,'converged',0,0)
    upper=forward(*base,2,1)['total_catch_numbers']
    target('upper_endpoint',*base,upper,'numbers',0,2,1,'converged',2,0)
    target('upper_too_low',*base,50,'numbers',0,'.1',1,'not_bracketed','.1',0)
    target('lower_too_high',*base,50,'numbers',2,3,1,'not_bracketed',2,0)
    target('asymptote_not_bracketed',*base,100,'numbers',0,2,1,'not_bracketed',2,0)
    target('above_population',*base,101,'numbers',0,2,1,'target_above_limit',2,0,atol=1000)
    _,n,m,s,shares,w,_,dt=cases[4]
    target('above_vulnerable_population',n,m,s,shares,w,80,'numbers',0,2,dt,'target_above_limit',2,0)
    _,n,m,s,shares,w,_,dt=cases[5]
    target('zero_population',n,m,s,shares,w,0,'numbers',0,2,dt,'non_identifiable',0,0)
    _,n,m,s,shares,w,_,dt=cases[6]
    target('zero_duration',n,m,s,shares,w,1,'numbers',0,2,dt,'target_above_limit',0,0)
    _,n,m,s,shares,w,_,dt=cases[7]
    target('flat_positive_target',n,m,s,shares,w,'1e-12','numbers',0,2,dt,'target_above_limit',0,0,atol=1)
    _,n,m,s,shares,w,_,dt=cases[8]
    target('zero_weight_biomass',n,m,s,shares,w,0,'biomass',0,2,dt,'non_identifiable',0,0)
    _,n,m,s,shares,w,_,dt=cases[9]
    target('zero_active_share',n,m,s,shares,w,0,'numbers',0,2,dt,'non_identifiable',0,0)
    target('iteration_limit',*base,50,'numbers',0,2,1,'max_iterations',1,1,atol='1e-12',rtol=0,maxit=1)
    target('width_limit',*base,50,'numbers',0,2,1,'fishing_tolerance',2,0,ftol=10)
    target('count_target_large_weights',[100],[0],[[1]],[1],['1e308'],50,'numbers',0,2,1,'converged',D(2).ln())
    write('catch_targets.csv',['case','numbers','natural','selectivity','shares','weights','target','catch_type','lower','upper','dt',
                              'catch_tolerance','relative_tolerance','fishing_tolerance','max_iterations','status','expected_fishing','expected_catch','expected_iterations'],targets)
print(f'{len(cases)} forward cases / {len(expected)} fields; {len(curve_inputs)} curves / {len(curve_expected)} fields; {len(targets)} solver cases')
