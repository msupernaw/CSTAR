using CSTAR, Test
function _fit_test_check(a,text)
 if text=="~"
  @test a===nothing
 else
  bits=split(text,'|')
  if all(x->x in ("true","false"),bits)
   @test (a isa AbstractVector ? collect(a) : [a]) == (bits.=="true")
  else
   _obs_test_close(a,_obs_test_vec(text))
  end
 end
end
_fit_test_fn(kind)=kind=="quadratic" ? x->sum(i*(v-1)^2 for (i,v) in enumerate(x)) : kind=="coupled" ? x->(x[1]+2*x[2])^2+3*x[1] : kind=="cubic" ? x->sum(x.^3) : kind=="infinite" ? x->Inf : x->sum(i*v for (i,v) in enumerate(x))
@testset "fit diagnostics" begin
 for (file,expected) in (("fit_gradient_checks.csv","fit_gradient_expected.csv"),("fit_bounds.csv","fit_bounds_expected.csv"))
  values=Dict()
  for r in _obs_test_rows(file)
   call=file=="fit_bounds.csv" ? ()->parameter_bound_diagnostics((_obs_test_vec(x) for x in r[2:4])...,parse(Float64,r[5])) : ()->check_gradient(_obs_test_vec(r[2]),_obs_test_vec(r[3]),parse(Float64,r[4]),parse(Float64,r[5]))
   if r[6]=="error"
    @test_throws ArgumentError call()
   else
    values[r[1]]=call()
   end
  end
  for r in _obs_test_rows(expected)
   _fit_test_check(getproperty(values[r[1]],Symbol(r[2])),r[3])
  end
 end
 for r in _obs_test_rows("fit_finite_differences.csv")
  p=_obs_test_vec(r[3]);f=_fit_test_fn(r[2]);step=parse(Float64,r[4])
  if r[5]=="error"
   @test_throws ArgumentError finite_difference_gradient(f,p,step)
  else
   v=finite_difference_gradient(f,p,step);_obs_test_close(v.objective,parse(Float64,r[5]));_obs_test_close(v.gradient,_obs_test_vec(r[6]),1e-7);_obs_test_close(v.forward_steps,_obs_test_vec(r[7]),1e-15);_obs_test_close(v.backward_steps,_obs_test_vec(r[8]),1e-15);@test v.evaluations==2*length(p)+1
  end
 end
 values=Dict()
 for r in _obs_test_rows("fit_reports.csv")
  obj=assemble_objective(["survey","ages"],_obs_test_vec(r[9]));g=r[2]=="~" ? nothing : _obs_test_vec(r[2])
  call=()->make_fit_result(["q","midpoint"],[.02,3],[-3.9,0],obj,parse(Float64,r[3]),g,"test/backend",r[4],"backend detail",parse(Float64,r[5]),parse(Float64,r[6]),parse(Float64,r[7]),parse(Float64,r[8]))
  if r[10]=="error"
   @test_throws ArgumentError call()
  else
   v=call();@test v.parameter_names==["q","midpoint"]&&v.optimizer=="test/backend"&&v.message=="backend detail";values[r[1]]=merge(v,(objective_total=v.objective.total,))
  end
 end
 for r in _obs_test_rows("fit_reports_expected.csv")
  if r[2]=="backend_status"
   @test values[r[1]].backend_status==r[3]
  else
   _fit_test_check(getproperty(values[r[1]],Symbol(r[2])),r[3])
  end
 end
 p=[2,1];count=Ref(0);f=x->begin count[]+=1;v=sum(x.*x);x[1]=999;v end
 v=finite_difference_gradient(f,p);_obs_test_close(v.gradient,[4,2],1e-7);@test count[]==5&&p==[2,1]
 @test_throws ArgumentError finite_difference_gradient(1,[1])
 @test_throws ErrorException finite_difference_gradient(x->error("callback failure"),[1])
 for bad in (true,[],im,"1",nothing)
  @test_throws ArgumentError finite_difference_gradient(f,[bad])
  @test_throws ArgumentError check_gradient([bad],[0])
  @test_throws ArgumentError parameter_bound_diagnostics([0],[bad],[1])
 end
 p=[.02,3];g=[0.,0.];obj=assemble_objective(["data"],[2]);v=make_fit_result(["q","m"],p,[-3.9,0],obj,2,g,"backend","converged","ok",-1,10)
 @test v.converged;v.parameters[1]=999;v.gradient[1]=999;@test p[1]==.02&&g[1]==0
end
