using CSTAR, Test
@testset "Dirichlet multinomial" begin
 results=Dict()
 for r in _obs_test_rows("dirichlet_multinomial_cases.csv")
  c,p=_obs_test_vec(r[2]),_obs_test_vec(r[3]);t=parse(Float64,r[4])
  if r[5]=="error"
   @test_throws ArgumentError dirichlet_multinomial_nll(c,p,t)
  else
   e=parse(Float64,r[5]);_obs_test_close(dirichlet_multinomial_nll(c,p,t),e,0<e<1e-100 ? 1e-323 : 1e-7)
  end
  if r[6]=="yes"
   results[r[1]]=dirichlet_multinomial_residuals(c,p,t)
  else
   @test_throws ArgumentError dirichlet_multinomial_residuals(c,p,t)
  end
 end
 for r in _obs_test_rows("dirichlet_multinomial_expected.csv")
  _obs_test_close(getproperty(results[r[1]],Symbol(r[2])),_obs_test_vec(r[3]))
 end
 for r in _obs_test_rows("dirichlet_multinomial_ess.csv")
  n,t=parse.(Float64,r[1:2])
  if r[3]=="error"
   @test_throws ArgumentError dirichlet_multinomial_effective_sample_size(n,t)
  else
   _obs_test_close(dirichlet_multinomial_effective_sample_size(n,t),parse(Float64,r[3]))
  end
 end
 c,p=[2,3,5],[.2,.3,.5]
 for t in (.001,.1,1,10,1e4,1e12,1e308)
  _obs_test_close(dirichlet_multinomial_nll(c,p,t),dirichlet_multinomial_nll(reverse(c),reverse(p),t))
  d=dirichlet_multinomial_residuals(c,p,t)
  @test 1<=d.effective_sample_size<=10
  _obs_test_close(d.count_variances,10 .*p.*(1 .-p).*d.variance_inflation)
 end
 _obs_test_close(dirichlet_multinomial_nll(c,p,1e12),multinomial_nll(c,p),1e-9)
 for t in (.1,2,20)
  probability=sum(exp(-dirichlet_multinomial_nll([a,b,5-a-b],p,t)) for a in 0:5 for b in 0:(5-a))
  _obs_test_close(probability,1)
  total=sum(exp(-dirichlet_multinomial_nll([a,3-a,2],p,t)) for a in 0:3)
  _obs_test_close(total,exp(-dirichlet_multinomial_nll([3,2],[.5,.5],t)))
 end
 for bad in (true,[],im,"1")
  @test_throws ArgumentError dirichlet_multinomial_nll([1],[1],bad)
  @test_throws ArgumentError dirichlet_multinomial_effective_sample_size(bad,1)
 end
end
