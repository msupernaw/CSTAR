"""Run from the repository root with PYTHONPATH=packages/python."""
from cstar import (von_bertalanffy, length_weight, maturity_logistic95,
                   allometric_fecundity, survival, age_length_key)

print('age,length,weight,mature_fraction,surviving_fraction,eggs_per_survivor')
lengths = [von_bertalanffy(100, .2, 0, age) for age in range(1, 11)]
for age, length in enumerate(lengths, start=1):
    mature = maturity_logistic95(age, 3, 6)
    print(age, length, length_weight(length, .01, 3), mature, survival(.2, age),
          mature*allometric_fecundity(length, 2, 3), sep=',')
key = age_length_key(lengths, [.1]*len(lengths), [0,20,40,60,80,float('inf')], 'lognormal')
assert all(abs(sum(row)-1) < 1e-12 for row in key)
