using CSTAR, Test
function _adaptive_refit(mode,x)
 if mode=="plateau";return (nll=abs(x)<=1 ? abs(x) : abs(x)<=2 ? 1.0 : abs(x)-1,accepted=true);end
 if mode=="better_lower"&&x==-1||mode=="better_upper"&&x==1;return (nll=-1.,accepted=true);end
 if mode=="infinite_lower"&&x==-1;return (nll=Inf,accepted=true);end
 if mode=="roundoff_lower"&&x==-1;return (nll=-5e-9,accepted=true);end
 accepted=!(mode=="reject_lower"&&x==-1||mode=="reject_upper"&&x==1||mode=="reject_later_upper"&&x==.75)
 return (nll=x*x-(mode=="negative_offset" ? 100 : 0),accepted=accepted)
end
@testset "adaptive profile refinement" begin
 results=Dict();traces=Dict()
 for row in _obs_test_rows("adaptive_profiling_cases.csv")
  p=likelihood_profile(_obs_test_vec(row[3]),_obs_test_vec(row[4]),_prof_test_flags(row[5]),parse(Float64,row[6]),parse(Float64,row[7]),parse(Float64,row[8]))
  trace=Float64[];refit=x->(push!(trace,x);_adaptive_refit(row[2],x))
  args=(p,refit,parse(Float64,row[9]),parse(Float64,row[10]),parse(Float64,row[11]))
  if row[12]=="error"
   @test_throws ArgumentError refine_profile_interval(args...)
   @test isempty(trace)
  else
   value=refine_profile_interval(args...);results[row[1]]=value;traces[row[1]]=trace
   @test value.status==row[12]
   @test value.evaluations==length(trace)==length(unique(trace))
  end
 end
 for row in _obs_test_rows("adaptive_profiling_expected.csv")
  result=results[row[1]];field=row[2];text=row[3]
  value=field=="callback_parameters" ? traces[row[1]] : startswith(field,"profile.") ? getproperty(result.profile,Symbol(field[9:end])) : getproperty(result,Symbol(field))
  if text=="~"
   @test value===nothing || isempty(value)
  elseif field in ("status","lower_status","upper_status","profile.status")
   @test value==text
  else
   e=split(text,'|');expected=all(s->s in ("true","false"),e) ? e.=="true" : _obs_test_vec(text)
   @test (value isa AbstractVector ? value : [value])==expected
  end
 end
 p=likelihood_profile([-2,0,2],[4,0,4],trues(3),0,0);refit=x->(nll=x*x,accepted=true)
 value=refine_profile_interval(p,refit,.5,1e-9,100)
 @test value.complete && value.evaluations<=100
 for (side,root) in ((:lower,-sqrt(.5)),(:upper,sqrt(.5)))
  b=getproperty(value,Symbol(side,"_bracket"))
  @test b[1]<=root<=b[2]
  @test b[2]-b[1]<=1e-9
  @test abs(getproperty(value,side)-root)<=.5e-9
 end
 value.profile.grid[1]=-999;@test p.grid==[-2,0,2]
 mutated=(;p...,status="fake",delta_nll=fill(999,3));@test refine_profile_interval(mutated,refit,.5,.125,100).complete
 for bad in (NamedTuple(),(nll=0,),(nll=true,accepted=true),(nll=[0],accepted=true),(nll=0,accepted=1),(nll=NaN,accepted=false),(nll=-Inf,accepted=false))
  @test_throws ArgumentError refine_profile_interval(p,x->bad)
 end
 @test_throws ArgumentError refine_profile_interval(p,nothing)
 @test_throws ArgumentError refine_profile_interval(p,refit,.5,true)
 @test_throws ArgumentError refine_profile_interval(p,refit,.5,.1,true)
 throwing=x->throw(ErrorException("callback failed"))
 @test_throws ErrorException refine_profile_interval(p,throwing)
 q=likelihood_profile([1,nextfloat(1.)],[0,4],trues(2),1,0)
 precision=refine_profile_interval(q,throwing,.5,1e-20,100)
 @test precision.upper_status=="precision_limit" && precision.evaluations==0
 huge=likelihood_profile([-1.7e308,-1e308,1e308],[.49,0,4],trues(3),-1e308,0)
 value=refine_profile_interval(huge,x->(nll=(x/1e308+1)^2,accepted=true),.5,1.1e308,2)
 @test value.upper==-5e307 && value.evaluations==1
end
