# julia --project=packages/julia examples/life_history.jl
using CSTAR
lengths = [von_bertalanffy(100,.2,0,age) for age in 1:10]
for (age, length) in enumerate(lengths)
    println((age=age, length=length, weight=length_weight(length,.01,3),
             mature_fraction=maturity_logistic95(age,3,6), surviving_fraction=survival(.2,age)))
end
key = age_length_key(lengths,fill(.1,10),[0,20,40,60,80,Inf],"lognormal")
@assert all(abs.(sum(key;dims=2).-1) .< 1e-12)
