"""PYTHONPATH=packages/python python3 examples/estimation.py (from root).
Noiseless recovery example, not a general optimizer API or uncertainty analysis.
"""
import csv
import math
from pathlib import Path
import cstar as cs


def golden(f,lo,hi):
    ratio=(math.sqrt(5)-1)/2;c=hi-ratio*(hi-lo);d=lo+ratio*(hi-lo)
    fc,fd=f(c),f(d)
    for _ in range(64):
        if fc<fd:
            hi,d,fd=d,c,fc;c=hi-ratio*(hi-lo);fc=f(c)
        else:
            lo,c,fc=c,d,fd;d=lo+ratio*(hi-lo);fd=f(d)
    return (lo+hi)/2


def run_estimation_example():
    with (Path(__file__).resolve().parents[1]/'tests/fixtures/estimation_recovery.csv').open() as stream:row=next(csv.DictReader(stream))
    observed,sd=float(row['observed_index']),float(row['sd'])
    counts=[float(row['count_1']),float(row['count_2'])];evaluations=0
    def objective(uq,um):
        nonlocal evaluations
        evaluations+=1;q=cs.positive_transform(uq);midpoint=cs.bounded_transform(um,.5,5.5)
        selection=[cs.selectivity_logistic(a,midpoint,math.log(3)) for a in (2,4)]
        survey=cs.survey_index([100,100],[.2,.2],selection,[1,1],.5,q)
        p=cs.observed_age_composition(survey['vulnerable_numbers_at_age'],[[.9,.1],[.1,.9]])
        # MLE reparameterization: no parameter-transform Jacobian is added.
        return cs.assemble_objective(['survey_index','age_composition'],
              [cs.normal_nll(observed,survey['expected_index'],sd),cs.multinomial_nll(counts,p)])
    def fit_q(um):return golden(lambda uq:objective(uq,um)['total'],math.log(.001),math.log(.2))
    um=golden(lambda u:objective(fit_q(u),u)['total'],-4,4);uq=fit_q(um)
    q,midpoint=cs.positive_transform(uq),cs.bounded_transform(um,.5,5.5);answer=objective(uq,um)
    known=objective(cs.inverse_positive_transform(float(row['catchability'])),cs.inverse_bounded_transform(float(row['midpoint']),.5,5.5))
    assert abs(q-float(row['catchability']))<1e-7 and abs(midpoint-float(row['midpoint']))<1e-5
    assert abs(answer['total']-known['total'])<1e-9
    assert objective(uq+.1,um)['total']>answer['total'] and objective(uq,um+.1)['total']>answer['total']
    return dict(catchability=q,midpoint=midpoint,evaluations=evaluations,objective=answer)


if __name__=='__main__':print(run_estimation_example())
