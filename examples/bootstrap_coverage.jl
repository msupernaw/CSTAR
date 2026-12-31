# julia --startup-file=no --project=packages/julia examples/bootstrap_coverage.jl
using CSTAR
function run_bootstrap_coverage(verbose=true)
 root=normpath(joinpath(@__DIR__,"../tests/fixtures"));rows(file)=[split(chomp(line),',') for line in readlines(joinpath(root,file))[2:end]]
 covers(p,b)=b[1]-1e-12<=p<=b[2]+1e-12
 function fit(n,k)
  point=k/n;cost=multinomial_nll([k,n-k],[point,1-point]);g=k==0 ? n : k==n ? -n : -k/point+(n-k)/(1-point)
  return (estimate=point,accepted=isfinite(cost)&&box_gradient_diagnostics([point],[g],[0],[1],1e-8).stationary)
 end
 draws=Dict();for r in rows("bootstrap_binomial_draws.csv");push!(get!(draws,(parse(Int,r[1]),parse(Int,r[2])),Tuple{Int,Int}[]),(parse(Int,r[3]),parse(Int,r[4])));end
 refs=Dict((parse(Int,r[1]),parse(Int,r[2]),String(r[3]))=>r for r in rows("bootstrap_binomial_expected.csv"))
 decisions=Dict((String(r[1]),parse(Int,r[2]),String(r[3]))=>r for r in rows("bootstrap_coverage_membership.csv"))
 expected=Dict((String(r[1]),String(r[2]),String(r[3]))=>parse(Float64,r[4]) for r in rows("bootstrap_coverage_expected.csv"))
 outer=Dict((String(r[1]),parse(Int,r[2]))=>parse(Int,r[3]) for r in rows("profile_coverage_counts.csv"))
 cache=Dict();attempted=failed=0
 for meta in rows("bootstrap_binomial_meta.csv")
  n,k,b=parse.(Int,meta[1:3]);level=parse(Float64,meta[5]);point=fit(n,k);@assert point.accepted;point=point.estimate
  estimates=Float64[];flags=Bool[]
  for (j,frequency) in draws[(n,k)];r=fit(n,j);@assert frequency>0;append!(estimates,fill(r.estimate,frequency));append!(flags,fill(r.accepted,frequency));end
  @assert length(estimates)==b
  masses=[exp(-multinomial_nll([j,n-j],[point,1-point])) for j in 0:n]
  @assert abs(sum(masses)-1)<1e-12 && abs(sum((0:n)./n.*masses)-point)<1e-12
  @assert abs(sum(masses.*((0:n)./n.-point).^2)-point*(1-point)/n)<1e-12
  tail=(1-level)/2;cdf=cumsum(masses);qlo=(findfirst(>=(tail),cdf)-1)/n;qhi=(findfirst(>=(1-tail),cdf)-1)/n;reports=Dict()
  for method in ("percentile","basic")
   report=bootstrap_interval(point,estimates,flags,level,method);@assert report.status=="ok" && report.successful==b && report.failed==0
   ideal=method=="percentile" ? [qlo,qhi] : [point+(point-qhi),point+(point-qlo)];r=refs[(n,k,method)]
   for (field,index) in ((:bootstrap_mean,4),(:bias,5),(:standard_error,6),(:bias_mc_standard_error,7),(:lower,8),(:upper,9));@assert abs(getproperty(report,field)-parse(Float64,r[index]))<1e-11;end
   @assert all(abs.(ideal.-parse.(Float64,r[10:11])).<1e-11)
   reports[method]=(report=report,ideal=ideal)
  end
  cache[(n,k)]=reports;attempted+=b;failed+=b-sum(flags)
 end
 summaries=Dict()
 for scenario in rows("profile_coverage_scenarios.csv")
  name=String(scenario[1]);n=parse(Int,scenario[2]);p=parse(Float64,scenario[3]);reps=parse(Int,scenario[4]);cutoff=parse(Float64,scenario[6])
  for method in ("percentile","basic")
   covered=lr_count=total=0;mass_inside=Float64[];ideal_inside=Float64[];lr_mass=Float64[];weighted_bias=Float64[]
   for k in 0:n
    item=cache[(n,k)][method];report=item.report;inside=covers(p,[report.lower,report.upper]);ideal_flag=covers(p,item.ideal);r=decisions[(name,k,method)]
    @assert inside==(r[4]=="true") && ideal_flag==(r[5]=="true")
    frequency=outer[(name,k)];cost=multinomial_nll([k,n-k],[p,1-p]);mass=exp(-cost);baseline=multinomial_nll([k,n-k],[k/n,1-k/n]);lr_inside=cost-baseline<=cutoff
    covered+=frequency*inside;lr_count+=frequency*lr_inside;total+=frequency
    inside&&push!(mass_inside,mass);ideal_flag&&push!(ideal_inside,mass);lr_inside&&push!(lr_mass,mass);push!(weighted_bias,frequency*report.bias/reps)
   end
   @assert total==reps;exact=sum(mass_inside)
   values=(covered_replicates=covered,observed_coverage=covered/reps,conditional_coverage=exact,limiting_coverage=sum(ideal_inside),outer_mc_standard_error=sqrt(exact*(1-exact)/reps),mean_estimated_bias=sum(weighted_bias),lr_observed_coverage=lr_count/reps,lr_exact_coverage=sum(lr_mass),bootstrap_failed_fits=failed)
   for field in propertynames(values);@assert abs(getproperty(values,field)-expected[(name,method,string(field))])<1e-11;end
   summaries[(name,method)]=values
   verbose&&println((scenario=name,method=method,observed=values.observed_coverage,fixed_B=exact,limiting=values.limiting_coverage,LR=values.lr_exact_coverage,outer_mc_se=values.outer_mc_standard_error))
  end
 end
 original=cache[(20,1)]["percentile"].report;damaged=copy(original.replicate_estimates);flags=copy(original.accepted);damaged[1]=NaN;flags[1]=false
 partial=bootstrap_interval(original.estimate,damaged,flags);absent=bootstrap_interval(original.estimate,fill(NaN,length(flags)),falses(length(flags)))
 @assert partial.status=="partial" && partial.failed==1 && partial.successful==length(flags)-1
 @assert absent.status=="insufficient_success" && absent.lower===nothing && absent.successful==0
 @assert length(cache)==122 && attempted==122*1999 && failed==0
 verbose&&println((bootstrap_attempts=attempted,failed=failed,injected_failure_status=partial.status))
 return (summaries=summaries,datasets=length(cache),attempted=attempted,failed=failed,failure_demo=partial,insufficient_demo=absent)
end
run_bootstrap_coverage()
