# julia --project=packages/julia examples/selectivity.jl
using CSTAR
grid=collect(0:10)
curve(x)=selectivity_double_logistic(x,3,1,7,1)
raw=selectivity_on_grid(grid,curve)
scaled=selectivity_on_grid(grid,curve;normalize=true)
for (x,r,s) in zip(grid,raw,scaled)
    println((coordinate=x,raw_double_logistic=r,grid_normalized=s))
end
@assert maximum(raw) < 1 && maximum(scaled) == 1
table(x)=selectivity_tabulated(x,[0,5,10],[0,2,1],"zero")
@assert table(5) == 2 && table(11) == 0
@assert maximum(selectivity_on_grid(grid,table;normalize=true)) == 1
