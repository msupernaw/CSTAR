using CSTAR, Test
function _sr_test_field(v,key)
 for k in split(key,'.');v=getproperty(v,Symbol(k));end
 return v
end
@testset "stochastic recruitment" begin
 results=Dict()
 for r in _obs_test_rows("stochastic_recruitment_paths.csv")
  args=(_obs_test_vec(r[2]),parse(Float64,r[3]),parse(Float64,r[4]),r[5],parse(Float64,r[6]));b=_obs_test_vec(r[7])
  if r[9]=="error"
   @test_throws ArgumentError recruitment_deviation_path(args...)
   @test_throws ArgumentError stochastic_recruitment(b,args...,r[8])
  else
   p=recruitment_deviation_path(args...);v=stochastic_recruitment(b,args...,r[8]);@test p==v.path;results[r[1]]=v
  end
 end
 for r in _obs_test_rows("stochastic_recruitment_path_expected.csv")
  v=_sr_test_field(results[r[1]],r[2])
  if r[2] in ("parameterization","path.initialization")
   @test v==r[3]
  else
   _obs_test_close(v,_obs_test_vec(r[3]),r[2] in ("recruitment","baseline","path.innovation_sds","path.marginal_variances") ? 1e-323 : 1e-12)
  end
 end
 results=Dict()
 for r in _obs_test_rows("stochastic_recruitment_nll.csv")
  args=(_obs_test_vec(r[2]),parse(Float64,r[3]),parse(Float64,r[4]),r[5],parse(Float64,r[6]))
  if r[7]=="error"
   @test_throws ArgumentError recruitment_deviation_diagnostics(args...)
   @test_throws ArgumentError recruitment_deviation_nll(args...)
  else
   v=recruitment_deviation_diagnostics(args...);results[r[1]]=v;_obs_test_close(v.total_nll,parse(Float64,r[7]));_obs_test_close(recruitment_deviation_nll(args...),v.total_nll)
  end
 end
 for r in _obs_test_rows("stochastic_recruitment_nll_expected.csv")
  v=_sr_test_field(results[r[1]],r[2])
  if r[2]=="path.initialization"
   @test v==r[3]
  else
   _obs_test_close(v,_obs_test_vec(r[3]),r[2] in ("path.innovation_sds","path.marginal_variances") ? 1e-323 : 1e-10)
  end
 end
 for r in _obs_test_rows("stochastic_recruitment_scaling.csv")
  args=([_obs_test_vec(x) for x in r[2:5]]...,r[6])
  if r[7]=="error"
   @test_throws ArgumentError apply_recruitment_deviations(args...)
  else
   _obs_test_close(apply_recruitment_deviations(args...),_obs_test_vec(r[7]),1e-323)
  end
 end
 z=[1,-.5,0,2,-1];b=fill(500,5);sigma=.3
 for rho in (0,.6,-.6), mode in ("stationary","conditional")
  initial=mode=="conditional" ? .7 : 0
  v=stochastic_recruitment(b,z,sigma,rho,mode,initial);p=v.path;d=recruitment_deviation_diagnostics(p.deviations,sigma,rho,mode,initial)
  _obs_test_close(d.path.standardized_innovations,z)
  _obs_test_close(d.total_nll,sum(normal_nll(x,0,1) for x in z)+sum(log.(p.innovation_sds)))
  median=stochastic_recruitment(b,z,sigma,rho,mode,initial,"median").recruitment
  _obs_test_close(median,v.recruitment.*exp.(p.marginal_variances./2))
  _obs_test_close(stochastic_recruitment(b.*100,z,sigma,rho,mode,initial).recruitment,v.recruitment.*100)
 end
 _obs_test_close(recruitment_deviation_path(z,sigma).deviations,sigma.*z)
 @test stochastic_recruitment(b,z,0,.6,"conditional",2).recruitment==b
 _obs_test_close(stochastic_recruitment(b,z,sigma,.6,"conditional",0).recruitment,stochastic_recruitment(b,z,sigma,.6,"conditional",2).recruitment)
 v=stochastic_recruitment(b,z,sigma);v.baseline[1]=999;v.path.standardized_innovations[1]=999;@test b[1]==500&&z[1]==1&&recruitment_deviation_path([1],1e-160).deviations[1]>0
 @test_throws ArgumentError stochastic_recruitment([500],z,sigma)
 for bad in (true,[],im,"1",nothing)
  @test_throws ArgumentError recruitment_deviation_path([bad],.3)
  @test_throws ArgumentError recruitment_deviation_path([0],bad)
  @test_throws ArgumentError recruitment_deviation_diagnostics([bad],.3)
  @test_throws ArgumentError apply_recruitment_deviations([bad],[0],[0],[0])
 end
end
