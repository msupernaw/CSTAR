import math
import unittest
import cstar as cs
import test_observations as obs


def mat(text):return [] if text in ('','~') else [obs.vec(row) for row in text.split(';')]
def flat(value):return [x for row in value for x in row] if value and isinstance(value[0],list) else value


class AgeingErrorTests(unittest.TestCase):
    close=obs.ObservationTests.close

    def test_references(self):
        for row in obs.rows('ageing_error.csv'):
            r=row['routine'];fn=getattr(cs,r)
            if r=='ageing_error_normal':args=[obs.vec(row[k]) for k in ('means','sds','edges')]
            elif r=='validate_ageing_error':args=[mat(row['first'])]
            elif r=='compose_ageing_error':args=[mat(row[k]) for k in ('first','second')]
            else:args=[obs.vec(row['values']),mat(row['first'])]
            with self.subTest(case=row['case']):
                if row['expected']=='error':
                    with self.assertRaises(ValueError):fn(*args)
                else:
                    value=fn(*args);self.close(flat(value),obs.vec(row['expected'].replace(';','|')),1e-323)
                    if r in ('ageing_error_normal','validate_ageing_error','compose_ageing_error'):
                        self.assertTrue(all(all(0<=x<=1 for x in a) and abs(math.fsum(a)-1)<1e-12 for a in value))

    def test_properties(self):
        e=[[.8,.2,0],[.1,.8,.1],[0,.3,.7]];b=[[1,0],[1,0],[0,1]];c=[[.7,.3],[.2,.8]];n=[100,50,20]
        self.close(cs.apply_ageing_error(n,e),[85,66,19])
        self.close(sum(cs.apply_ageing_error(n,e)),sum(n))
        self.close(cs.apply_ageing_error(n,cs.compose_ageing_error(e,b)),cs.apply_ageing_error(cs.apply_ageing_error(n,e),b))
        self.close(flat(cs.compose_ageing_error(cs.compose_ageing_error(e,b),c)),flat(cs.compose_ageing_error(e,cs.compose_ageing_error(b,c))))
        self.close(cs.observed_age_composition(n,e),cs.age_composition(cs.apply_ageing_error(n,e)))
        self.close(cs.observed_age_composition(n,e),cs.observed_age_composition([x*100 for x in n],e))
        self.close(cs.observed_age_composition([1e308,1e308],[[1],[1]]),[1])
        m=cs.ageing_error_normal([1,2,3],[.5,1,0],[-math.inf,1.5,2.5,math.inf])
        translated=cs.ageing_error_normal([11,12,13],[.5,1,0],[-math.inf,11.5,12.5,math.inf])
        scaled=cs.ageing_error_normal([10,20,30],[5,10,0],[-math.inf,15,25,math.inf])
        self.close(flat(m),flat(translated));self.close(flat(m),flat(scaled))
        # True-to-observed direction, not its transpose; no arbitrary row normalization.
        with self.assertRaises(ValueError):cs.validate_ageing_error(list(map(list,zip(*e))))
        copy=cs.validate_ageing_error(e);copy[0][0]=0
        result=cs.compose_ageing_error(e,b);result[0][0]=0
        self.assertEqual(e,[[.8,.2,0],[.1,.8,.1],[0,.3,.7]]);self.assertEqual(n,[100,50,20])
        self.assertTrue(math.isfinite(cs.multinomial_nll([85,66,19],cs.observed_age_composition(n,e))))

    def test_types(self):
        for bad in (True,1j,'1',None):
            with self.assertRaises(ValueError):cs.apply_ageing_error([bad],[[1]])
            with self.assertRaises(ValueError):cs.validate_ageing_error([[bad]])
            with self.assertRaises(ValueError):cs.ageing_error_normal([bad],[1],[-math.inf,math.inf])
            with self.assertRaises(ValueError):cs.ageing_error_normal([1],[1],[-math.inf,bad,math.inf])
        for fn in (lambda:cs.ageing_error_normal(1,[1],[-math.inf,math.inf]),lambda:cs.apply_ageing_error([1],[1])):
            with self.assertRaises(ValueError):fn()
