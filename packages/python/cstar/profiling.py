"""Evaluated likelihood profiles and grid-based intervals; specs/profiling.md."""
import math
from numbers import Real
from .observations import _check,_finite
from .fit_diagnostics import _vector


def likelihood_profile(grid,nll,accepted,reference_parameter,reference_nll,nll_tolerance=1e-8):
    """Validate supplied nuisance-refit costs; rejected/nonfinite refits remain explicit gaps."""
    grid=_vector(grid)
    try:nll=list(nll);accepted=list(accepted)
    except TypeError as error:raise ValueError('Expected profile vectors') from error
    _check(len(grid)==len(nll)==len(accepted) and len(grid)<=2147483647)
    _check(all(a<b for a,b in zip(grid,grid[1:])) and all(isinstance(v,bool) for v in accepted))
    _check(all(isinstance(v,Real) and not isinstance(v,bool) for v in nll))
    try:nll=[float(v) for v in nll]
    except (ValueError,OverflowError) as error:raise ValueError('Invalid profile cost') from error
    _check(all(not math.isnan(v) and v!=-math.inf for v in nll))
    ref,base,tol=_finite(reference_parameter,reference_nll,nll_tolerance);_check(tol>=0 and ref in grid)
    valid=[a and math.isfinite(v) for a,v in zip(accepted,nll)];delta=[];better=False
    for v,ok in zip(nll,valid):
        if ok:
            d=_finite(v-base)[0];better=better or d < -tol;delta.append(max(0.0,d))
        else:delta.append(math.inf)
    anchor=grid.index(ref);anchor_ok=valid[anchor] and abs(nll[anchor]-base)<=tol
    if anchor_ok:delta[anchor]=0.0
    status='invalid_anchor' if not anchor_ok else 'better_minimum' if better else 'ok'
    return dict(grid=grid,nll=nll,accepted=accepted,valid=valid,delta_nll=delta,reference_parameter=ref,reference_nll=base,
                nll_tolerance=tol,status=status,usable=status=='ok',failed_points=len(grid)-sum(valid),accepted_points=sum(valid))


def profile_likelihood_interval(profile,cutoff=1.920729410347062):
    """Piecewise-linear threshold crossings for the sampled component containing the reference fit."""
    _check(isinstance(profile,dict))
    try:p=likelihood_profile(profile['grid'],profile['nll'],profile['accepted'],profile['reference_parameter'],profile['reference_nll'],profile['nll_tolerance'])
    except (KeyError,TypeError) as error:raise ValueError('Invalid profile record') from error
    cutoff,=_finite(cutoff);_check(cutoff>0)
    result=dict(profile=p,cutoff=cutoff,lower=None,upper=None,lower_status='invalid_profile',upper_status='invalid_profile',
                lower_bracket=None,upper_bracket=None,complete=False,status=p['status'],sampled_components=0)
    if not p['usable']:return result
    inside=[v and d<=cutoff for v,d in zip(p['valid'],p['delta_nll'])]
    result['sampled_components']=sum(v and (i==0 or not inside[i-1]) for i,v in enumerate(inside))
    anchor=p['grid'].index(p['reference_parameter'])
    for side,direction in [('lower',-1),('upper',1)]:
        inner=anchor;outer=inner+direction
        while 0<=outer<len(p['grid']):
            if not p['valid'][outer]:result[side+'_status']='failed_refit';break
            if p['delta_nll'][outer]>cutoff:
                a=p['grid'][inner];b=p['grid'][outer];di=p['delta_nll'][inner];do=p['delta_nll'][outer]
                fraction=(cutoff-di)/(do-di)
                value=a if di==cutoff else _finite(a*(1-fraction)+b*fraction)[0]
                result[side]=value;result[side+'_status']='grid_point' if di==cutoff else 'interpolated'
                result[side+'_bracket']=sorted([a,b]);break
            inner=outer;outer+=direction
        else:result[side+'_status']='grid_limit'
    result['complete']=result['lower'] is not None and result['upper'] is not None
    result['status']='complete' if result['complete'] else 'incomplete'
    return result


def refine_profile_interval(profile,refit,cutoff=1.920729410347062,parameter_tolerance=1e-6,max_evaluations=100):
    """Bisect existing profile crossings using qualified refits; one shared callback budget."""
    initial=profile_likelihood_interval(profile,cutoff);p=initial['profile']
    tolerance,budget=_finite(parameter_tolerance,max_evaluations)
    _check(callable(refit) and tolerance>0 and budget.is_integer() and 0<=budget<=2147483647-len(p['grid']))
    result=dict(profile=p,cutoff=initial['cutoff'],parameter_tolerance=tolerance,max_evaluations=int(budget),evaluations=0,
                lower_evaluations=0,upper_evaluations=0,lower=None,upper=None,lower_status=initial['lower_status'],
                upper_status=initial['upper_status'],lower_bracket=initial['lower_bracket'],upper_bracket=initial['upper_bracket'],
                complete=False,status=p['status'] if not p['usable'] else 'incomplete',sampled_components=initial['sampled_components'])
    if not p['usable']:return result
    for side in ('lower','upper'):
        bracket=initial[side+'_bracket']
        if bracket is None:continue
        outer,inner=bracket if side=='lower' else bracket[::-1]
        while True:
            lo,hi=sorted([inner,outer]);result[side+'_bracket']=[lo,hi]
            width=hi-lo;mid=lo+width/2 if math.isfinite(width) else lo/2+hi/2
            if width<=tolerance:
                result[side]=mid;result[side+'_status']='converged';break
            if result['evaluations']>=budget:result[side+'_status']='evaluation_limit';break
            if not lo<mid<hi:result[side+'_status']='precision_limit';break
            sample=refit(mid)
            _check(isinstance(sample,dict) and 'nll' in sample and 'accepted' in sample)
            from bisect import bisect_left
            at=bisect_left(p['grid'],mid)
            grid=p['grid'][:];cost=p['nll'][:];accepted=p['accepted'][:]
            grid.insert(at,mid);cost.insert(at,sample['nll']);accepted.insert(at,sample['accepted'])
            p=likelihood_profile(grid,cost,accepted,p['reference_parameter'],p['reference_nll'],p['nll_tolerance'])
            result['profile']=p;result['evaluations']+=1;result[side+'_evaluations']+=1
            if not p['usable']:
                result['lower']=result['upper']=None
                result['lower_status']=result['upper_status']=p['status'];result['status']=p['status']
                result['sampled_components']=0;return result
            if not p['valid'][at]:result[side+'_status']='failed_refit';break
            if p['delta_nll'][at]<=cutoff:inner=mid
            else:outer=mid
    result['complete']=result['lower'] is not None and result['upper'] is not None
    result['status']='complete' if result['complete'] else 'incomplete'
    result['sampled_components']=profile_likelihood_interval(p,cutoff)['sampled_components']
    return result


__all__=['likelihood_profile','profile_likelihood_interval','refine_profile_interval']
