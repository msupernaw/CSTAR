using CSTAR, Test
function _boot_close(a,b)
 a=a isa AbstractVector ? a : [a];b=b isa AbstractVector ? b : [b];@test length(a)==length(b)
 for (x,y) in zip(a,b);@test isnan(y) ? isnan(x) : abs(x-y)<=(y==0 ? 1e-14 : 1e-11*abs(y));end
end
@testset "bootstrap intervals" begin
 results=Dict()
 for r in _obs_test_rows("bootstrap_cases.csv")
  args=(parse(Float64,r[2]),_obs_test_vec(r[3]),_prof_test_flags(r[4]),parse(Float64,r[5]),r[6])
  if r[7]=="error";@test_throws ArgumentError bootstrap_interval(args...)
  else;v=bootstrap_interval(args...);@test v.status==r[7];results[r[1]]=v;end
 end
 for r in _obs_test_rows("bootstrap_expected.csv")
  v=getproperty(results[r[1]],Symbol(r[2]));s=r[3]
  if s=="~";@test v===nothing||isempty(v)
  elseif r[2] in ("method","status");@test v==s
  else
   e=split(s,'|')
   if all(s->s in ("true","false"),e);@test (v isa AbstractVector ? v : [v])==(e.=="true")
   else;_boot_close(v,_obs_test_vec(s));end
  end
 end
 values=[0,1,2,4,9];flags=trues(5)
 for method in ("percentile","basic")
  a=bootstrap_interval(3,values,flags,.95,method);b=bootstrap_interval(3,reverse(values),flags,.95,method)
  for field in (:bootstrap_mean,:bias,:standard_error,:bias_mc_standard_error,:lower,:upper);_boot_close(getproperty(a,field),getproperty(b,field));end
  shifted=bootstrap_interval(10,values.+7,flags,.95,method);_boot_close(shifted.lower,a.lower+7);_boot_close(shifted.upper,a.upper+7);_boot_close(shifted.bias,a.bias);_boot_close(shifted.standard_error,a.standard_error)
  reflected=bootstrap_interval(-6,-2 .*values,flags,.95,method);_boot_close(reflected.lower,-2*a.upper);_boot_close(reflected.upper,-2*a.lower);_boot_close(reflected.bias,-2*a.bias);_boot_close(reflected.standard_error,2*a.standard_error)
  a.replicate_estimates[1]=999;a.successful_estimates[1]=999;a.accepted[1]=false
  @test values==[0,1,2,4,9] && all(flags)
 end
 @test_throws ArgumentError bootstrap_interval(true,[0,1],trues(2))
 @test_throws ArgumentError bootstrap_interval(0,[true,false],trues(2))
 @test_throws ArgumentError bootstrap_interval(0,[0,1],[1,1])
 @test_throws ArgumentError bootstrap_interval(0,[0,1],trues(2),true)
end
