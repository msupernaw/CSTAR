"""Independent direct Decimal per-recruit equations and analytic SPR roots."""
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


def model(m,f,w,mat,t,ff,plus):
    m=list(map(dec,m));f=[list(map(dec,row)) for row in f];w=list(map(dec,w));mat=list(map(dec,mat));t=dec(t);ff=dec(ff)
    z=[m[a]+sum(row[a] for row in f) for a in range(len(m))]
    n=[D(1)]
    for rate in z[:-1]: n.append(n[-1]*(-rate).exp())
    if plus: n[-1] /= 1-(-z[-1]).exp()
    survivors=[n[a]*(-z[a]).exp() for a in range(len(m))]
    def deaths(a,rate): return D(0) if rate == 0 else n[a]*rate/z[a]*(1-(-z[a]).exp())
    catches=[[deaths(a,row[a]) for a in range(len(m))] for row in f]
    yields=[[row[a]*w[a] for a in range(len(m))] for row in catches]
    return {'numbers_per_recruit':n,'total_mortality':z,'survivors_per_recruit':survivors,
            'natural_deaths_per_recruit':[deaths(a,m[a]) for a in range(len(m))],
            'catch_numbers_per_recruit':catches,'yield_per_recruit':yields,
            'fleet_catch_numbers_per_recruit':[sum(row) for row in catches],'fleet_yield_per_recruit':[sum(row) for row in yields],
            'total_catch_numbers_per_recruit':sum(sum(row) for row in catches),'total_yield_per_recruit':sum(sum(row) for row in yields),
            'biomass_per_recruit':sum(n[a]*w[a] for a in range(len(m))),
            'spawning_biomass_per_recruit':sum(n[a]*w[a]*mat[a]*ff*(-z[a]*t).exp() for a in range(len(m))),
            'terminal_outflow_per_recruit':D(0) if plus else survivors[-1]}


def at_level(m,sel,shares,w,mat,t,ff,plus,level):
    fishing=[[dec(level)*dec(share)*dec(s) for s in row] for share,row in zip(shares,sel)]
    value=model(m,fishing,w,mat,t,ff,plus)
    baseline=model(m,[],w,mat,t,ff,plus)['spawning_biomass_per_recruit']
    return value,value['spawning_biomass_per_recruit']/baseline


with localcontext() as context:
    context.prec=750
    ln2=D(2).ln();half=ln2/2;quarter=ln2/4
    cases=[
        ('single_unfished',[ln2],[],[2],[1],0,1,True),
        ('multi_unfished',[ln2]*3,[],[1,2,3],[0,'.5',1],'.5','.5',True),
        ('two_fleets',[half]*3,[[0,quarter,half],[half,quarter,0]],[1,2,4],[0,'.5',1],'.5','.5',True),
        ('truncated_zero_rates',[0,0,0],[],[1,1,1],[1,1,1],1,1,False),
        ('single_truncated',[0],[['.3']],[2],[1],1,'.5',False),
        ('single_fished',['.2'],[['.3']],[2],[1],'.25',1,True),
        ('zero_weights',[1],[['.1']],[0],[0],0,1,True),
        ('zero_females',['.2'],[['.3']],[2],[1],0,0,True),
        ('tiny_terminal',['1e-308'],[],['1e-308'],[1],0,1,True),
        ('weighted_tiny_cohort',[1000,'.2'],[],[0,'1e308'],[0,1],0,1,True),
    ]
    inputs=[];expected=[]
    for name,m,f,w,mat,t,ff,plus in cases:
        inputs.append([name,encode(m),encode(f),encode(w),encode(mat),t,ff,int(plus)])
        for field,value in model(m,f,w,mat,t,ff,plus).items(): expected.append([name,field,encode(value)])
    write('per_recruit_cases.csv',['case','natural','fishing','weights','maturity','spawn_time','female_fraction','plus_group'],inputs)
    write('per_recruit_expected.csv',['case','field','expected'],expected)
    eq_rows=[]
    for total,plus in [([0],False),([ln2],True),([ln2]*3,True),([0,0,0],False),(['.1','.2','.3'],False)]:
        n=model(total,[],[1]*len(total),[1]*len(total),0,1,plus)['numbers_per_recruit']
        eq_rows.append([encode(total),int(plus),encode(n)])
    for total,plus in [([],True),([-1],False),([0],True),([1,0],True),(['1e-320'],True),(['NaN'],False),(['Inf'],True)]:
        eq_rows.append([encode(total),int(plus),'error'])
    write('per_recruit_equilibrium.csv',['total','plus_group','expected'],eq_rows)
    curve_cases=[
        ('truncated',['.2'],[[1]],[1],[2],[1],1,1,False,[0,'.1','.5',1,2]),
        ('multi',['.2']*3,[[0,'.5',1],['.2',1,'.5']],['.6','.4'],[1,2,4],[0,'.5',1],'.25','.5',True,[0,'.1','.5',1,'.1']),
        ('raw_selectivity',[ln2],[[1],[2]],['.25','.75'],[3],[1],0,1,True,[0,'.2',1]),
    ]
    curve_inputs=[];curve_outputs=[]
    for name,m,sel,shares,w,mat,t,ff,plus,levels in curve_cases:
        curve_inputs.append([name,encode(m),encode(sel),encode(shares),encode(w),encode(mat),t,ff,int(plus),encode(levels)])
        values=[at_level(m,sel,shares,w,mat,t,ff,plus,level) for level in levels]
        fields={'fishing_levels':list(map(dec,levels)),'spr':[pair[1] for pair in values],
                'spawning_biomass_per_recruit':[pair[0]['spawning_biomass_per_recruit'] for pair in values],
                'total_yield_per_recruit':[pair[0]['total_yield_per_recruit'] for pair in values],
                'fleet_yield_per_recruit':[pair[0]['fleet_yield_per_recruit'] for pair in values]}
        for field,value in fields.items(): curve_outputs.append([name,field,encode(value)])
    write('spr_curve_cases.csv',['case','natural','selectivity','shares','weights','maturity','spawn_time','female_fraction','plus_group','levels'],curve_inputs)
    write('spr_curve_expected.csv',['case','field','expected'],curve_outputs)
    roots=[]
    def root(name,m,sel,shares,w,mat,t,ff,plus,target,lower,upper,status,f,iterations=-1,stol='1e-10',ftol='1e-10',maxit=200):
        achieved=at_level(m,sel,shares,w,mat,t,ff,plus,f)[1]
        roots.append([name,encode(m),encode(sel),encode(shares),encode(w),encode(mat),encode(dec(target)),lower,upper,t,ff,int(plus),stol,ftol,maxit,status,encode(dec(f)),encode(achieved),iterations])
    base=(['.2'],[[1]],[1],[2],[1])
    root('single_plus_start',*base,0,1,True,'.4',0,10,'converged',-(1-(1-(-D('.2')).exp())/D('.4')).ln()-D('.2'))
    root('single_plus_end',*base,1,1,True,'.4',0,10,'converged',(1+((D('.2')).exp()-1)/D('.4')).ln()-D('.2'))
    root('single_truncated',*base,1,1,False,'.4',0,2,'converged',-D('.4').ln())
    multi=curve_cases[1]
    _,m,sel,shares,w,mat,t,ff,plus,_=multi
    target=at_level(m,sel,shares,w,mat,t,ff,plus,D('.5'))[1]
    root('multi_midpoint',m,sel,shares,w,mat,t,ff,plus,target,0,1,'converged','.5',1)
    root('lower_endpoint',*base,1,1,False,1,0,2,'converged',0,0)
    root('upper_endpoint',*base,1,1,False,(-D(2)).exp(),0,2,'converged',2,0)
    root('unreachable_floor',*base,0,1,True,'.1',0,10,'not_bracketed',10,0)
    root('flat_spr',*base,0,1,False,'.4',0,10,'not_bracketed',0,0)
    root('bounds_above_root',*base,1,1,False,'.4',2,3,'not_bracketed',2,0)
    root('iteration_limit',*base,1,1,False,'.4',0,2,'max_iterations',1,1,stol='1e-12',ftol='1e-14',maxit=1)
    root('width_limit',*base,1,1,False,'.4',0,2,'fishing_tolerance',2,0,ftol=10)
    write('spr_targets.csv',['case','natural','selectivity','shares','weights','maturity','target','lower','upper','spawn_time','female_fraction','plus_group','spr_tolerance','fishing_tolerance','max_iterations','status','expected_fishing','expected_spr','expected_iterations'],roots)
print(f'{len(cases)} per-recruit cases / {len(expected)} fields; {len(eq_rows)} equilibrium cases; {len(curve_cases)} curves / {len(curve_outputs)} fields; {len(roots)} SPR solver cases')
