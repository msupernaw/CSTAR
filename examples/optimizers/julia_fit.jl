# Optional Optim.jl adapter, Optim 2.3+. See README.md in this directory.
using CSTAR, Optim
function verify_box_optimum()
 objective(x)=(x[1]+1)^2+(x[2]-3)^2+4
 gradient(x)=[2*(x[1]+1),2*(x[2]-3)]
 gradient!(storage,x)=(storage.=gradient(x))
 fit=Optim.optimize(objective,gradient!,[0.,-2.],[2.,1.],[1.,0.],Optim.LBFGSB())
 @assert Optim.converged(fit)
 point=[Optim.minimizer(fit);2.];g=[gradient(Optim.minimizer(fit));-4.]
 diagnostic=box_gradient_diagnostics(point,g,[0,-2,2],[2,1,2])
 @assert diagnostic.stationary && diagnostic.gradient_inf_norm==4 && diagnostic.kkt_inf_norm==0
 @assert all(abs.(point.-[0,1,2]).<1e-10)
 println((box_optimum=point,raw_gradient=diagnostic.gradient_inf_norm,kkt_residual=diagnostic.kkt_inf_norm))
end
verify_box_optimum()
function run_optimizer_example()
 root=normpath(joinpath(@__DIR__,"../.."))
 data=[parse.(Float64,split(line,',')) for line in readlines(joinpath(root,"tests/fixtures/optimizer_recovery.csv"))[2:end]]
 starts=[parse.(Float64,split(line,',')) for line in readlines(joinpath(root,"tests/fixtures/optimizer_starts.csv"))[2:end]]
 physical(u)=[positive_transform(u[1]),bounded_transform(u[2],.5,5.5),positive_transform(u[3])]
 function objective(u,observations=data)
  q,m,mort=physical(u);s=[selectivity_logistic(a,m,log(3)) for a in (2,4)];labels=String[];terms=Float64[]
  for (i,row) in enumerate(observations)
   survey=survey_index([100,100],[mort,mort],s,[1,1],row[2],q)
   p=observed_age_composition(survey.vulnerable_numbers_at_age,[.9 .1;.1 .9])
   append!(labels,["index_$i","ages_$i"]);append!(terms,[normal_nll(row[3],survey.expected_index,row[4]),multinomial_nll(row[5:6],p)])
  end
  return assemble_objective(labels,terms)
 end
 function gradient(u,observations=data)
  q,m,mort=physical(u);k=log(3);s=[selectivity_logistic(a,m,k) for a in (2,4)];ds=-k.*s.*(1 .-s);total=sum(s);dt=sum(ds);chain=(m-.5)*(5.5-m)/5
  p=.1+.8*s[1]/total;dp=.8*(ds[1]*total-s[1]*dt)/total^2*chain;g=zeros(3)
  for row in observations
   t=row[2];pred=q*100*exp(-mort*t)*total;factor=(pred-row[3])/row[4]^2
   g .+= [factor*pred,factor*pred*dt/total*chain+(-row[5]/p+row[6]/(1-p))*dp,factor*(-mort*t*pred)]
  end
  return g
 end
 function uncertainty_summary(report)
  point=report.optimizer_parameters;numerical=finite_difference_hessian(gradient,point);@assert numerical.symmetry_passed
  curvature=covariance_from_hessian(numerical.raw_hessian);@assert curvature.success
  values=report.parameters;J=[values[1] 0 0;0 (values[2]-.5)*(5.5-values[2])/5 0;0 0 values[3]]
  transformed=delta_method_covariance(curvature.covariance,J);intervals=wald_intervals(point,curvature.standard_errors)
  lo=physical(intervals.lower);hi=physical(intervals.upper);@assert all(lo.<values.<hi)
  refs=Dict(split(line,',';limit=2)[1]=>parse.(Float64,split(replace(split(line,',';limit=2)[2],';'=>'|'),'|')) for line in readlines(joinpath(root,"tests/fixtures/uncertainty_optimizer_expected.csv"))[2:end])
  outputs=Dict("hessian"=>vec(permutedims(numerical.hessian)),"covariance"=>vec(permutedims(curvature.covariance)),"standard_errors"=>curvature.standard_errors,"physical_covariance"=>vec(permutedims(transformed.covariance)),"physical_standard_errors"=>transformed.standard_errors)
  for (key,expected) in refs
   @assert all(abs.(outputs[key].-expected).<=1e-7 .+1e-4.*abs.(expected))
  end
  println((physical_se=transformed.standard_errors,transformed_intervals=collect(zip(lo,hi))))
  return (curvature=curvature,physical=transformed,working_intervals=intervals)
 end
 function profile_summary(reference_report)
  nominal=[parse.(Float64,split(line,',')) for line in readlines(joinpath(root,"tests/fixtures/profiling_optimizer_grid.csv"))[2:end]]
  expected=Dict(split(line,',')[1]=>parse(Float64,split(line,',')[2]) for line in readlines(joinpath(root,"tests/fixtures/profiling_optimizer_expected.csv"))[2:end])
  ref=reference_report.parameters[2];points=sort(unique([[row[1] for row in nominal];ref]))
  function refit_profile(fixed_parameter,limit=500)
   fixed_coordinate=inverse_bounded_transform(fixed_parameter,.5,5.5)
   embed(free)=[free[1],fixed_coordinate,free[2]]
   nuisance_gradient(free)=gradient(embed(free))[[1,3]]
   nuisance_gradient!(out,free)=copyto!(out,nuisance_gradient(free))
   candidate=Optim.optimize(free->objective(embed(free)).total,nuisance_gradient!,[-7.,-4.],[-1.,0.],reference_report.optimizer_parameters[[1,3]],Optim.LBFGSB(),Optim.Options(iterations=limit,g_abstol=1e-8,f_reltol=1e-14))
   candidate_point=Optim.minimizer(candidate);candidate_full=embed(candidate_point);candidate_physical=physical(candidate_full)
   @assert abs(candidate_physical[2]-fixed_parameter)<1e-12
   candidate_status=Optim.converged(candidate) ? "converged" : Optim.iteration_limit_reached(candidate) ? "iteration_limit" : "failed"
   return make_fit_result(["catchability","mortality"],candidate_physical[[1,3]],candidate_point,objective(candidate_full),Optim.minimum(candidate),nuisance_gradient(candidate_point),"Optim.jl/LBFGSB (nuisance)",candidate_status,sprint(show,candidate),Optim.iterations(candidate),Optim.f_calls(candidate),1e-4)
  end
  costs=zeros(length(points));accepted=falses(length(points));nuisance_reports=Any[nothing for _ in points]
  for k in eachindex(points)
   if points[k]==ref
    costs[k]=reference_report.objective.total;accepted[k]=reference_report.converged
   else
    candidate_report=refit_profile(points[k]);costs[k]=candidate_report.objective.total;accepted[k]=candidate_report.converged;nuisance_reports[k]=candidate_report
   end
  end
  profile=likelihood_profile(points,costs,accepted,ref,reference_report.objective.total,1e-7);@assert profile.usable
  interval=profile_likelihood_interval(profile,expected["cutoff"]);@assert interval.complete&&interval.sampled_components==1
  @assert abs(interval.lower-expected["lower_grid"])<1e-5&&abs(interval.upper-expected["upper_grid"])<1e-5
  @assert abs(interval.lower-expected["lower_exact"])<5e-4&&abs(interval.upper-expected["upper_exact"])<5e-4
  for row in nominal
   index=findfirst(==(row[1]),points)
   if profile.valid[index];@assert abs(profile.delta_nll[index]-row[2])<1e-5;end
  end
  adaptive_reports=[]
  function qualified_refit(value)
   report=refit_profile(value);push!(adaptive_reports,(parameter=value,report=report))
   return (nll=report.objective.total,accepted=report.converged)
  end
  refined=refine_profile_interval(profile,qualified_refit,expected["cutoff"],1e-6,100)
  @assert refined.complete && refined.evaluations==length(adaptive_reports)<=100
  for side in (:lower,:upper)
   b=getproperty(refined,Symbol(side,"_bracket"))
   @assert abs(getproperty(refined,side)-expected[string(side,"_exact")])<1e-6 && b[2]-b[1]<=1e-6
  end
  println((refined_midpoint=(refined.lower,refined.upper),new_nuisance_refits=refined.evaluations))
  gap=argmin(abs.(points.-2.9));limited_profile=refit_profile(points[gap],1);@assert !limited_profile.converged
  incomplete_cost=copy(costs);incomplete_flags=copy(accepted);incomplete_cost[gap]=limited_profile.objective.total;incomplete_flags[gap]=limited_profile.converged
  blocked=profile_likelihood_interval(likelihood_profile(points,incomplete_cost,incomplete_flags,ref,reference_report.objective.total,1e-7),expected["cutoff"])
  @assert !blocked.complete&&blocked.lower===nothing&&blocked.lower_status=="failed_refit"
  println((midpoint_profile=(interval.lower,interval.upper),exact=(expected["lower_exact"],expected["upper_exact"]),rejected_points=profile.failed_points,failed_refit_check=blocked.lower_status))
  return (profile=profile,interval=interval,nuisance_reports=nuisance_reports,blocked=blocked,refined=refined,adaptive_reports=adaptive_reports)
 end
 function bootstrap_refit(b_observations,b_start,b_limit=500)
  b_fn(u)=objective(u,b_observations).total;b_gr(u)=gradient(u,b_observations);b_gr!(storage,u)=copyto!(storage,b_gr(u))
  b_fit=Optim.optimize(b_fn,b_gr!,[-7.,-3.,-4.],[-1.,3.,0.],copy(b_start),Optim.LBFGSB(),Optim.Options(iterations=b_limit,g_abstol=1e-6,f_reltol=1e-14))
  b_point=Optim.minimizer(b_fit);b_status=Optim.converged(b_fit) ? "converged" : Optim.iteration_limit_reached(b_fit) ? "iteration_limit" : "failed"
  b_report=make_fit_result(["catchability","midpoint","mortality"],physical(b_point),b_point,objective(b_point,b_observations),Optim.minimum(b_fit),b_gr(b_point),"Optim.jl/LBFGSB (bootstrap)",b_status,sprint(show,b_fit),Optim.iterations(b_fit),Optim.f_calls(b_fit),1e-4)
  b_box=box_gradient_diagnostics(b_report.optimizer_parameters,b_report.gradient,[-7,-3,-4],[-1,3,0],1e-4)
  return (report=b_report,box=b_box,accepted=b_report.backend_status=="converged"&&b_report.objective_consistent&&b_box.stationary)
 end
 function bootstrap_summary(b_reference)
  @assert b_reference.converged
  b_read(file)=[parse.(Float64,split(line,',')) for line in readlines(joinpath(root,"tests/fixtures",file))[2:end]]
  b_settings=only(b_read("optimizer_bootstrap_settings.csv"));b_draws=b_read("optimizer_bootstrap_data.csv");b_oracle=b_read("optimizer_bootstrap_fit_expected.csv");b_full=b_read("optimizer_bootstrap_summary_expected.csv")
  b_tolerances=[2e-7,2e-5,2e-5];b_names=["catchability","midpoint","mortality"];b_datasets=[];b_reports=[];b_parameters=b_reference.parameters
  b_selection=[selectivity_logistic(a,b_parameters[2],log(3)) for a in (2,4)];b_prob=.1+.8*b_selection[1]/sum(b_selection)
  for b_index in 1:Int(b_settings[1])
   b_rows=filter(r->r[1]==b_index,b_draws);b_observations=deepcopy(data);@assert length(b_rows)==5
   for b_i in 1:5
    b_d=b_rows[b_i];b_design=data[b_i];b_n=Int(b_design[5]+b_design[6]);b_u=b_d[4]
    @assert b_d[2]==b_i && b_d[5]==b_design[2] && b_d[6]==b_design[4] && b_d[7]==b_n && 0<b_u<1
    b_mass=(1-b_prob)^b_n;b_cdf=b_mass;b_k=0
    while b_u>b_cdf && b_k<b_n;b_k+=1;b_mass*=(b_n-b_k+1)/b_k*b_prob/(1-b_prob);b_cdf+=b_mass;end
    b_prediction=survey_index([100,100],fill(b_parameters[3],2),b_selection,[1,1],b_design[2],b_parameters[1]).expected_index
    b_observed=b_prediction+b_design[4]*b_d[3]
    @assert abs(b_observed-b_d[8])<1e-6 && b_k==b_d[9] && b_n-b_k==b_d[10]
    b_observations[b_i][3]=b_observed;b_observations[b_i][5]=b_k;b_observations[b_i][6]=b_n-b_k
   end
   push!(b_datasets,b_observations)
   if b_index in (1,100,199)||b_oracle[b_index][6]==1
    @assert check_gradient(gradient(b_reference.optimizer_parameters,b_observations),finite_difference_gradient(u->objective(u,b_observations).total,b_reference.optimizer_parameters).gradient).passed
   end
   b_fitted=bootstrap_refit(b_observations,b_reference.optimizer_parameters);push!(b_reports,b_fitted)
   if b_fitted.accepted
    b_expected=b_oracle[b_index][2:4];@assert all(abs.(b_fitted.report.parameters.-b_expected).<=b_tolerances)
    b_u=[log(b_expected[1]),inverse_bounded_transform(b_expected[2],.5,5.5),log(b_expected[3])];b_cost=objective(b_u,b_observations).total
    @assert abs(b_cost-b_oracle[b_index][5])<1e-5 && abs(b_fitted.report.objective.total-b_cost)<1e-6
   else
    println((rejected_bootstrap=b_index,status=b_fitted.report.backend_status,message=b_fitted.report.message,kkt=b_fitted.box.kkt_inf_norm))
   end
  end
  b_flags=[r.accepted for r in b_reports];@assert length(b_flags)==199 && sum(b_flags)>=2;b_summaries=Dict()
  for b_j in 1:3,b_method in ("percentile","basic")
   b_raw=[r.report.parameters[b_j] for r in b_reports];b_answer=bootstrap_interval(b_parameters[b_j],b_raw,b_flags,b_settings[6],b_method)
   b_conditional=bootstrap_interval(b_parameters[b_j],[r[b_j+1] for r in b_oracle],b_flags,b_settings[6],b_method)
   b_fields=(:bootstrap_mean,:bias,:standard_error,:bias_mc_standard_error,:lower,:upper)
   for b_field in b_fields;@assert abs(getproperty(b_answer,b_field)-getproperty(b_conditional,b_field))<2*b_tolerances[b_j];end
   if all(b_flags)
    b_row=only(filter(r->r[1]==b_j&&r[2]==Int(b_method=="basic"),b_full))
    for (b_i,b_field) in enumerate(b_fields);@assert abs(getproperty(b_answer,b_field)-b_row[b_i+2])<2*b_tolerances[b_j];end
   end
   b_summaries[(b_names[b_j],b_method)]=b_answer
   println((bootstrap_parameter=b_names[b_j],method=b_method,interval=(b_answer.lower,b_answer.upper),bias=b_answer.bias,SE=b_answer.standard_error,bias_MC_SE=b_answer.bias_mc_standard_error,successful=b_answer.successful,failed=b_answer.failed))
  end
  b_limited=bootstrap_refit(b_datasets[1],b_reference.optimizer_parameters,1);@assert !b_limited.accepted && b_limited.report.backend_status!="converged"
  for b_j in 1:3
   b_raw=[[r.report.parameters[b_j] for r in b_reports];b_limited.report.parameters[b_j]];b_augmented=bootstrap_interval(b_parameters[b_j],b_raw,[b_flags;false]);b_answer=b_summaries[(b_names[b_j],"percentile")]
   @assert b_augmented.failed==199-sum(b_flags)+1 && b_augmented.successful==sum(b_flags) && b_augmented.lower==b_answer.lower && b_augmented.upper==b_answer.upper
  end
  b_stress_data=deepcopy(data);for b_row in b_stress_data;b_row[3]=2.;end
  b_stress=bootstrap_refit(b_stress_data,b_reference.optimizer_parameters);b_stress_expected=only(b_read("optimizer_bootstrap_bound_expected.csv"))
  @assert b_stress.accepted && b_stress.box.active_lower[3] && !b_stress.report.gradient_small
  @assert all(abs.(b_stress.report.parameters.-b_stress_expected[1:3]).<b_tolerances) && abs(b_stress.report.objective.total-b_stress_expected[4])<1e-6
  b_path=joinpath(root,"build/examples/bootstrap-julia.csv");mkpath(dirname(b_path))
  b_header=["kind","replicate","accepted","backend_status","message","objective_consistent","gradient_inf_norm","kkt_inf_norm","active_bounds","catchability","midpoint","mortality","objective","iterations","evaluations","log_catchability","midpoint_coordinate","log_mortality","objective_components","raw_gradient_converged","gradient_log_catchability","gradient_midpoint_coordinate","gradient_log_mortality","reported_objective","optimizer"]
  b_source=(report=b_reference,box=box_gradient_diagnostics(b_reference.optimizer_parameters,b_reference.gradient,[-7,-3,-4],[-1,3,0],1e-4),accepted=true)
  b_records=[(kind="reference",replicate=0,value=b_source)];append!(b_records,[(kind="bootstrap",replicate=i,value=r) for (i,r) in enumerate(b_reports)]);push!(b_records,(kind="limited_replay",replicate=1,value=b_limited));push!(b_records,(kind="boundary_stress",replicate=0,value=b_stress))
  b_quote(x)=string('"',replace(string(x),"\""=>"\"\""),'"')
  open(b_path,"w") do b_io
   println(b_io,join(b_header,','))
   for b_item in b_records
    b_v=b_item.value;b_r=b_v.report;b_b=b_v.box;b_components=join([string(n,'=',v) for (n,v) in zip(b_r.objective.names,b_r.objective.weighted_contributions)],'|')
    b_values=Any[b_item.kind,b_item.replicate,b_v.accepted,b_r.backend_status,b_r.message,b_r.objective_consistent,b_r.gradient_inf_norm,b_b.kkt_inf_norm,any(b_b.active_lower)||any(b_b.active_upper),b_r.parameters...,b_r.objective.total,b_r.iterations,b_r.evaluations,b_r.optimizer_parameters...,b_components,b_r.converged,b_r.gradient...,b_r.reported_objective,b_r.optimizer]
    println(b_io,join(b_quote.(b_values),','))
   end
  end
  println((bootstrap_accepted=sum(b_flags),attempted=199,limited_replay=b_limited.report.backend_status,boundary_stress_accepted=b_stress.accepted,reports=b_path))
  return (reports=b_reports,summaries=b_summaries,limited=b_limited,stress=b_stress)
 end
 scalar(u)=objective(u).total
 gradient!(g,u)=copyto!(g,gradient(u))
 lower=[-7.,-3.,-4.];upper=[-1.,3.,0.];reports=[]
 for entry in starts
  start=[inverse_positive_transform(entry[2]),inverse_bounded_transform(entry[3],.5,5.5),inverse_positive_transform(entry[4])]
  @assert check_gradient(gradient(start),finite_difference_gradient(scalar,start).gradient).passed
  result=Optim.optimize(scalar,gradient!,lower,upper,start,Optim.LBFGSB(),Optim.Options(iterations=500,g_abstol=1e-8,f_reltol=1e-14))
  point=Optim.minimizer(result);status=Optim.converged(result) ? "converged" : Optim.iteration_limit_reached(result) ? "iteration_limit" : "failed"
  report=make_fit_result(["catchability","midpoint","mortality"],physical(point),point,objective(point),Optim.minimum(result),gradient(point),"Optim.jl/LBFGSB",status,sprint(show,result),Optim.iterations(result),Optim.f_calls(result),1e-4)
  @assert report.converged && all(abs.(report.parameters.-[.02,3,.2]).<[1e-6,1e-4,1e-4])
  @assert check_gradient(gradient(point),finite_difference_gradient(scalar,point).gradient).passed
  @assert !parameter_bound_diagnostics(report.parameters,[0,.5,0],[Inf,5.5,Inf]).any_near_boundary
  uncertainty_summary(report)
  push!(reports,report);println((start=Int(entry[1]),parameters=report.parameters,total=report.objective.total,gradient=report.gradient_inf_norm,converged=report.converged))
 end
 b_reference_report=reports[argmin([r.objective.total for r in reports])]
 profile_summary(b_reference_report)
 bootstrap_summary(b_reference_report)
 start=[log(.01),inverse_bounded_transform(2,.5,5.5),log(.1)]
 limited=Optim.optimize(scalar,gradient!,lower,upper,start,Optim.LBFGSB(),Optim.Options(iterations=1))
 point=Optim.minimizer(limited);status=Optim.iteration_limit_reached(limited) ? "iteration_limit" : "failed"
 failed=make_fit_result(["catchability","midpoint","mortality"],physical(point),point,objective(point),Optim.minimum(limited),gradient(point),"Optim.jl/LBFGSB",status,sprint(show,limited),Optim.iterations(limited),Optim.f_calls(limited),1e-4)
 @assert !failed.converged && maximum(r.objective.total for r in reports)-minimum(r.objective.total for r in reports)<1e-7
 println((limited_run=failed.backend_status,converged=failed.converged));println(reports[1].objective)
 return reports
end
run_optimizer_example()
