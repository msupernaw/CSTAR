# julia --startup-file=no --project=packages/julia examples/profile_coverage.jl
using CSTAR
function run_profile_coverage(verbose=true)
 root=normpath(joinpath(@__DIR__,"../tests/fixtures"))
 rows(file)=[split(chomp(line),',') for line in readlines(joinpath(root,file))[2:end]]
 references=Dict((String(r[1]),parse(Int,r[2]))=>r for r in rows("profile_coverage_intervals_expected.csv"))
 frequencies=Dict((String(r[1]),parse(Int,r[2]))=>parse(Int,r[3]) for r in rows("profile_coverage_counts.csv"))
 expected=Dict((String(r[1]),String(r[2]))=>parse(Float64,r[3]) for r in rows("profile_coverage_expected.csv"))
 cache=Dict{Tuple{Int,Int,Float64,Float64},Tuple{Float64,Float64}}();summaries=Dict();callback_evaluations=0
 for scenario in rows("profile_coverage_scenarios.csv")
  name=String(scenario[1]);n=parse(Int,scenario[2]);p=parse(Float64,scenario[3]);replicates=parse(Int,scenario[4])
  cutoff=parse(Float64,scenario[6]);tolerance=parse(Float64,scenario[7]);covered=0;masses=Float64[];inside_masses=Float64[];total=0
  for k in 0:n
   objective(value)=multinomial_nll([k,n-k],[value,1-value])
   baseline=objective(k/n);key=(n,k,cutoff,tolerance)
   if !haskey(cache,key)
    epsilon=2.0^-30;grid=sort(unique([0.,epsilon,k/n,1-epsilon,1.]))
    profile=likelihood_profile(grid,objective.(grid),trues(length(grid)),k/n,baseline)
    refined=refine_profile_interval(profile,x->(nll=objective(x),accepted=true),cutoff,tolerance,100)
    @assert refined.profile.usable && refined.sampled_components==1 && refined.evaluations<=100
    endpoints=Float64[]
    for (side,boundary) in ((:lower,0.),(:upper,1.))
     endpoint=getproperty(refined,side)
     if endpoint===nothing
      @assert getproperty(refined,Symbol(side,"_status"))=="grid_limit"
      @assert isfinite(objective(boundary)) && objective(boundary)-baseline<=cutoff
      endpoint=boundary
     else
      b=getproperty(refined,Symbol(side,"_bracket"));@assert b[2]-b[1]<=tolerance
     end
     push!(endpoints,endpoint)
    end
    cache[key]=(endpoints[1],endpoints[2]);callback_evaluations+=refined.evaluations
   end
   lower,upper=cache[key];reference=references[(name,k)]
   @assert abs(lower-parse(Float64,reference[3]))<=tolerance/2+1e-12
   @assert abs(upper-parse(Float64,reference[4]))<=tolerance/2+1e-12
   cost=objective(p);delta=cost-baseline;inside=lower<=p<=upper
   @assert inside==(delta<=cutoff)==(reference[5]=="true")
   @assert abs(delta-parse(Float64,reference[6]))<1e-9
   @assert abs(-cost-parse(Float64,reference[7]))<1e-9
   mass=exp(-cost);push!(masses,mass);inside&&push!(inside_masses,mass)
   frequency=frequencies[(name,k)];@assert frequency>=0
   covered+=frequency*inside;total+=frequency
  end
  @assert total==replicates
  exact=sum(inside_masses);observed=covered/replicates
  values=(covered_replicates=covered,observed_coverage=observed,exact_coverage=exact,mc_standard_error=sqrt(exact*(1-exact)/replicates),nominal_coverage=.95,probability_mass_sum=sum(masses))
  @assert abs(values.probability_mass_sum-1)<1e-12
  for field in propertynames(values);@assert abs(getproperty(values,field)-expected[(name,string(field))])<1e-11;end
  summaries[name]=values
  verbose&&println((scenario=name,observed=observed,exact=exact,mc_standard_error=values.mc_standard_error,nominal=.95))
 end
 @assert length(cache)==122
 verbose&&println((distinct_intervals=length(cache),callback_evaluations=callback_evaluations))
 return (summaries=summaries,distinct_intervals=length(cache),callback_evaluations=callback_evaluations)
end
run_profile_coverage()
