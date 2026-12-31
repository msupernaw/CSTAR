"""PYTHONPATH=packages/python python3 examples/selectivity.py"""
from cstar import (selectivity_double_logistic,selectivity_on_grid,
                   selectivity_tabulated)

grid=list(range(11))
curve=lambda x: selectivity_double_logistic(x,3,1,7,1)
raw=selectivity_on_grid(grid,curve)
scaled=selectivity_on_grid(grid,curve,normalize=True)
print('coordinate,raw_double_logistic,grid_normalized')
for x,r,s in zip(grid,raw,scaled):
    print(x,r,s,sep=',')
assert max(raw) < 1 and max(scaled) == 1
# Tables retain relative values above one unless normalization is requested.
table=lambda x: selectivity_tabulated(x,[0,5,10],[0,2,1],'zero')
assert table(5) == 2 and table(11) == 0
assert max(selectivity_on_grid(grid,table,normalize=True)) == 1
