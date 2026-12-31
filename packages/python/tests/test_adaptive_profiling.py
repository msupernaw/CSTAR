import math
import unittest
import cstar as cs
import test_observations as obs


def flags(text):return [] if text=='~' else [v=='true' for v in text.split('|')]
def callback(mode,x):
    if mode=='plateau':return dict(nll=abs(x) if abs(x)<=1 else 1 if abs(x)<=2 else abs(x)-1,accepted=True)
    if mode=='better_lower' and x==-1 or mode=='better_upper' and x==1:return dict(nll=-1,accepted=True)
    if mode=='infinite_lower' and x==-1:return dict(nll=math.inf,accepted=True)
    if mode=='roundoff_lower' and x==-1:return dict(nll=-5e-9,accepted=True)
    accepted=not (mode=='reject_lower' and x==-1 or mode=='reject_upper' and x==1 or mode=='reject_later_upper' and x==.75)
    return dict(nll=x*x-(100 if mode=='negative_offset' else 0),accepted=accepted)


class AdaptiveProfilingTests(unittest.TestCase):
    def test_references(self):
        results={};traces={}
        for r in obs.rows('adaptive_profiling_cases.csv'):
            p=cs.likelihood_profile(obs.vec(r['grid']),obs.vec(r['nll']),flags(r['accepted']),float(r['reference_parameter']),float(r['reference_nll']),float(r['nll_tolerance']))
            trace=[]
            def refit(x):trace.append(x);return callback(r['callback'],x)
            args=(p,refit,float(r['cutoff']),float(r['parameter_tolerance']),float(r['max_evaluations']))
            with self.subTest(case=r['case']):
                if r['expected_status']=='error':
                    with self.assertRaises(ValueError):cs.refine_profile_interval(*args)
                    self.assertEqual(trace,[])
                else:
                    value=cs.refine_profile_interval(*args);results[r['case']]=value;traces[r['case']]=trace
                    self.assertEqual(value['status'],r['expected_status'])
                    self.assertEqual(value['evaluations'],len(trace));self.assertEqual(len(set(trace)),len(trace))
        for r in obs.rows('adaptive_profiling_expected.csv'):
            result=results[r['case']];field=r['field'];text=r['expected']
            value=traces[r['case']] if field=='callback_parameters' else result['profile'][field.split('.')[1]] if field.startswith('profile.') else result[field]
            with self.subTest(case=r['case'],field=field):
                if text=='~':self.assertTrue(value is None or value==[])
                elif field.split('.')[-1] in ('status','lower_status','upper_status'):self.assertEqual(value,text)
                else:
                    expected=text.split('|');expected=[v=='true' for v in expected] if all(v in ('true','false') for v in expected) else obs.vec(text)
                    self.assertEqual(value if isinstance(value,list) else [value],expected)

    def test_accuracy_callbacks_and_limits(self):
        p=cs.likelihood_profile([-2,0,2],[4,0,4],[True]*3,0,0)
        def refit(x):return dict(nll=x*x,accepted=True)
        result=cs.refine_profile_interval(p,refit,.5,1e-9,100)
        self.assertTrue(result['complete']);self.assertLessEqual(result['evaluations'],100)
        for side,root in [('lower',-math.sqrt(.5)),('upper',math.sqrt(.5))]:
            lo,hi=result[side+'_bracket'];self.assertLessEqual(lo,root);self.assertLessEqual(root,hi)
            self.assertLessEqual(hi-lo,1e-9);self.assertLessEqual(abs(result[side]-root),.5e-9)
        result['profile']['grid'][0]=-999;self.assertEqual(p['grid'],[-2,0,2])
        # Cached fields never override raw data, even when callbacks mutate the input record.
        p['status']='fake';p['delta_nll']=[999]*3
        def mutating(x):p['grid'][0]=-999;return refit(x)
        self.assertTrue(cs.refine_profile_interval(p,mutating,.5,.125,100)['complete'])
        p=cs.likelihood_profile([-2,0,2],[4,0,4],[True]*3,0,0)
        for bad in ({},{'nll':0},{'nll':True,'accepted':True},{'nll':[0],'accepted':True},{'nll':0,'accepted':1},{'nll':math.nan,'accepted':False},{'nll':-math.inf,'accepted':False}):
            with self.assertRaises(ValueError):cs.refine_profile_interval(p,lambda x:bad)
        with self.assertRaises(ValueError):cs.refine_profile_interval(p,None)
        with self.assertRaises(ValueError):cs.refine_profile_interval(p,refit,.5,True)
        with self.assertRaises(ValueError):cs.refine_profile_interval(p,refit,.5,.1,True)
        class CallbackError(RuntimeError):pass
        def throwing(x):raise CallbackError('callback failed')
        with self.assertRaises(CallbackError):cs.refine_profile_interval(p,throwing)
        q=cs.likelihood_profile([1,math.nextafter(1,math.inf)],[0,4],[True,True],1,0)
        precision=cs.refine_profile_interval(q,throwing,.5,1e-20,100)
        self.assertEqual(precision['upper_status'],'precision_limit');self.assertEqual(precision['evaluations'],0)
        huge=cs.likelihood_profile([-1.7e308,-1e308,1e308],[.49,0,4],[True]*3,-1e308,0)
        refined=cs.refine_profile_interval(huge,lambda x:dict(nll=(x/1e308+1)**2,accepted=True),.5,1.1e308,2)
        self.assertEqual(refined['upper'],-5e307);self.assertEqual(refined['evaluations'],1)
