"""Independent Decimal evaluation of recruitment equations; no CSTAR imports.

Run from any directory. 420-digit precision resolves the smallest shape-limit
cases before subtracting one. Outputs below exp(-800) are zero in doubles.
"""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VALID = []
INVALID = []


def reference(name, args):
    v = [D(str(x)) for x in args]
    if name == 'constant_recruitment':
        return v[0]
    s = v[-1]
    if s == 0:
        return D(0)
    if name == 'beverton_holt':
        a, b, s = v
        return a*s/(b+s)
    if name == 'beverton_holt_dep':
        a, b, c, s = v
        return a*s**c/(b+s**c)
    if name == 'beverton_holt_steepness':
        r0, phi0, h, s = v
        return 4*r0*h*s/((1-h)*r0*phi0+(5*h-1)*s)
    if name == 'ricker':
        a, b, s = v
        log_r = a.ln()+s.ln()-b*s
    elif name in ('ricker_equilibrium','ricker_steepness'):
        r0, phi0, p, s = v
        p = (5*p).ln()/D('.8') if name == 'ricker_steepness' else p
        log_r = (s/phi0).ln()+p*(1-s/(r0*phi0))
    elif name == 'shepherd':
        a, b, c, s = v
        return a*s/(1+(s/b)**c)
    elif name == 'deriso':
        a, b, c, s = v
        base = 1-b*c*s
        if c > 0 and base == 0:
            return D(0)
        log_r = a.ln()+s.ln()+(-b*s if c == 0 else base.ln()/c)
    else:
        raise ValueError(name)
    return D(0) if log_r < -800 else log_r.exp()


def add(name, *args):
    with localcontext() as ctx:
        ctx.prec = 420
        expected = reference(name, args)
    VALID.append((name, args, expected))


def bad(name, *args):
    INVALID.append((name, args, 'error'))


for r0 in (0,1,100,'1e308'):
    add('constant_recruitment',r0)
for s in (0,1,10,50,100,1000):
    add('beverton_holt',100,50,s)
    add('ricker',2,'.05',s)
    add('beverton_holt_dep',100,100,2,s)
    for c in ('.5',1,2):
        add('shepherd',2,50,c,s)
    for c in (-1,0,'.1'):
        if D(str(c))*D('.01')*s <= 1:
            add('deriso',2,'.01',c,s)
for h in ('.2','.20000000000000004','.75','.99999999999999'):
    for s in (0,1,100,500,1000):
        add('beverton_holt_steepness',100,5,h,s)
for h in ('.2','.20000000000000004','.75',1,2):
    for s in (0,1,100,500,1000):
        add('ricker_steepness',100,5,h,s)
for p in (0,1,3):
    for s in (0,100,500,1000):
        add('ricker_equilibrium',100,5,p,s)
for c in ('-1e-320','-1e-12',0,'1e-12','1e-320'):
    add('deriso',2,'.05',c,10)
for s in (0,5,9,10):
    add('deriso',2,'.1',1,s)
add('deriso',2,0,1,100)
add('ricker',2,0,100)
add('beverton_holt_dep',100,50,1,100)
# Cases whose naive products or denominators overflow, or lose tiny outputs.
add('beverton_holt','1e308','1e308','1e308')
add('beverton_holt','1e308','1e308','1e-308')
add('beverton_holt_dep','1e308','1e308',2,'1e154')
add('beverton_holt_dep','1e308','1e308',2,'1e-154')
add('ricker','1e308','1e-305','1e308')
add('ricker',2,'1e308','1e308')
add('ricker_equilibrium',1,'1e-308','1e-308',10)
add('ricker_equilibrium','1e-308',1,1,'1e308')
add('shepherd','1e308',1,2,'1e308')
add('shepherd',1,'1e308',2,'1e308')
add('shepherd',1,1,2,'1e-308')
add('deriso','1e308',1,-1,'1e308')
add('deriso',1,'1e308',-1,'1e308')
add('beverton_holt_steepness','1e150','1e150','.75','1e300')
add('ricker_steepness','1e150','1e150','.75','1e300')

bad('constant_recruitment',-1)
for name in ('beverton_holt','ricker'):
    bad(name,0,1,10); bad(name,1,-1,10); bad(name,1,1,-1)
bad('beverton_holt',1,0,10)
for name in ('beverton_holt_steepness','ricker_steepness','ricker_equilibrium'):
    p = '.75' if name != 'ricker_equilibrium' else 1
    for args in [(0,5,p,10),(100,0,p,10),(100,5,p,-1),
                 ('1e308','1e308',p,10),('1e-308','1e-308',p,10)]:
        bad(name,*args)
bad('beverton_holt_steepness',100,5,'.199',10)
bad('beverton_holt_steepness',100,5,1,10)
bad('ricker_steepness',100,5,'.199',10)
bad('ricker_equilibrium',100,5,-1,10)
for name in ('beverton_holt_dep','shepherd'):
    for args in [(0,1,2,10),(1,0,2,10),(1,1,0,10),(1,1,2,-1)]: bad(name,*args)
bad('beverton_holt_dep',100,50,'.9',10)
for args in [(0,1,1,1),(1,-1,1,1),(1,1,1,-1),(1,'.1',1,11)]: bad('deriso',*args)
for name,args in [('ricker',('1e308',0,'1e308')),
                  ('ricker_equilibrium',(1,'1e-308',0,10)),
                  ('deriso',('1e308',0,1,'1e308')),
                  ('shepherd',('1e308','1e308',1,'1e308'))]:
    bad(name,*args)
# Nonfinite values in each argument position must be rejected before zero shortcuts.
seen=set()
for name,args,_ in VALID:
    if name in seen: continue
    seen.add(name)
    for i in range(len(args)):
        for value in ('NaN','Inf'):
            values=list(args); values[i]=value; bad(name,*values)

for filename,rows in [('recruitment.csv',VALID),('recruitment_invalid.csv',INVALID)]:
    with (ROOT/'tests/fixtures'/filename).open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['routine']+[f'arg{i}' for i in range(1,5)]+['expected'])
        for name,args,expected in rows:
            writer.writerow([name]+[str(x) for x in args]+['']*(4-len(args))+[format(expected,'.35g') if isinstance(expected,D) else str(expected)])
print(f'{len(VALID)} valid and {len(INVALID)} invalid recruitment cases')
