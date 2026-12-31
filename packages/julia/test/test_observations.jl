using CSTAR, Test
_obs_test_vec(x)=x in ("","~") ? Float64[] : parse.(Float64,split(x,'|'))
_obs_test_rows(x)=[split(chomp(l),',') for l in readlines(joinpath(@__DIR__,"../../../tests/fixtures",x))[2:end]]
function _obs_test_close(a,b,atol=1e-10)
 a=a isa Real ? [a] : a;b=b isa Real ? [b] : b
 @test length(a)==length(b)
 for (x,y) in zip(a,b)
  @test !isnan(x)
  @test isinf(y) ? x==y : isfinite(x)&&abs(x-y)<=atol+1e-12*abs(y)
 end
end
@testset "observations" begin
 for r in _obs_test_rows("observations_scalar.csv")
  args=Any[parse(Float64,x) for x in r[2:4]];r[5]!="~" && push!(args,r[5]);f=getproperty(CSTAR,Symbol(r[1]))
  if r[6]=="error"
   @test_throws ArgumentError f(args...)
  else
   _obs_test_close(f(args...),parse(Float64,r[6]))
  end
 end
 results=Dict()
 for r in _obs_test_rows("survey_cases.csv")
  results[r[1]]=survey_index((_obs_test_vec(x) for x in r[2:5])...,parse(Float64,r[6]),parse(Float64,r[7]),r[8])
 end
 for r in _obs_test_rows("survey_expected.csv")
  a=getproperty(results[r[1]],Symbol(r[2]))
  if r[2]=="index_type"
   @test a==r[3]
  else
   _obs_test_close(a,_obs_test_vec(r[3]),1e-323)
  end
 end
 for r in _obs_test_rows("age_composition_cases.csv")
  if r[2]=="error"
   @test_throws ArgumentError age_composition(_obs_test_vec(r[1]))
  else
   _obs_test_close(age_composition(_obs_test_vec(r[1])),_obs_test_vec(r[2]),1e-323)
  end
 end
 results=Dict()
 for r in _obs_test_rows("multinomial_cases.csv")
  c,p=_obs_test_vec(r[2]),_obs_test_vec(r[3])
  if r[4]=="error"
   @test_throws ArgumentError multinomial_nll(c,p)
  else
   e=parse(Float64,r[4]);_obs_test_close(multinomial_nll(c,p),e,0<e<1e-100 ? 1e-323 : 1e-10)
  end
  if r[5]=="yes"
   results[r[1]]=multinomial_residuals(c,p)
  elseif r[5]=="error" || sum(c)==0
   @test_throws ArgumentError multinomial_residuals(c,p)
  end
 end
 for r in _obs_test_rows("multinomial_expected.csv")
  _obs_test_close(getproperty(results[r[1]],Symbol(r[2])),_obs_test_vec(r[3]))
 end
 @test_throws ArgumentError survey_index([1],[0],[1],[1],2)
 @test_throws ArgumentError survey_index([1],[0],[-1],[1],0)
 @test_throws ArgumentError survey_index([1],[0,0],[1],[1],0)
 @test_throws ArgumentError survey_index([1e308],[0],[1e308],[1],0,0)
end
