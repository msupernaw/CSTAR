using CSTAR, Test
_prof_test_flags(x)=x=="~" ? Bool[] : split(x,'|').=="true"
function _prof_test_check(a,s)
 if s=="~"
  @test a===nothing
 else
  v=split(s,'|')
  if all(x->x in ("true","false"),v)
   @test (a isa AbstractVector ? collect(a) : [a])==(v.=="true")
  else
   _obs_test_close(a,_obs_test_vec(s))
  end
 end
end
@testset "likelihood profiling" begin
 profiles=Dict();intervals=Dict()
 for r in _obs_test_rows("profiling_cases.csv")
  args=(_obs_test_vec(r[2]),_obs_test_vec(r[3]),_prof_test_flags(r[4]),parse(Float64,r[5]),parse(Float64,r[6]),parse(Float64,r[7]))
  if r[9]=="error"
   @test_throws ArgumentError likelihood_profile(args...)
  else
   p=likelihood_profile(args...);@test p.status==r[9];profiles[r[1]]=p;v=profile_likelihood_interval(p,parse(Float64,r[8]));intervals[r[1]]=v;@test v.profile==p
  end
 end
 for (file,values) in (("profiling_profile_expected.csv",profiles),("profiling_interval_expected.csv",intervals))
  for r in _obs_test_rows(file)
   v=getproperty(values[r[1]],Symbol(r[2]))
   if r[2] in ("status","lower_status","upper_status")
    @test v==r[3]
   else
    _prof_test_check(v,r[3])
   end
  end
 end
 grid=[-1,0,.5,1,1.5,2,3];eta=2 .-(grid.-1)./3;cost=7 .+(4 .*(grid.-1).^2+2 .*(grid.-1).*(eta.-2)+3 .*(eta.-2).^2)./2
 @test all(cost.<=7 .+2 .*(grid.-1).^2 .+1e-12)
 _obs_test_close((grid.-1).+3 .*(eta.-2),zeros(length(grid)))
 p=likelihood_profile(grid,cost,trues(length(grid)),1,7);v=profile_likelihood_interval(p,11/24);_obs_test_close(v.lower,.5);_obs_test_close(v.upper,1.5)
 shifted=profile_likelihood_interval(likelihood_profile(grid,cost.+1000,trues(length(grid)),1,1007),11/24);_obs_test_close(shifted.lower,v.lower);_obs_test_close(shifted.upper,v.upper)
 mutated=(;p...,delta_nll=fill(999,length(grid)),status="fake");_obs_test_close(profile_likelihood_interval(mutated,11/24).lower,.5)
 v.profile.grid[1]=-999;@test grid[1]==-1&&p.grid[1]==-1
 for cutoff in (0,-1,Inf,NaN)
  @test_throws ArgumentError profile_likelihood_interval(p,cutoff)
 end
 for bad in (1,nothing,"true")
  @test_throws ArgumentError likelihood_profile([0],[0],[bad],0,0)
 end
end
