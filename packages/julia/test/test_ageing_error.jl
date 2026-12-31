using CSTAR, Test
function _ae_test_mat(s)
 s in ("","~") && return zeros(0,0)
 rows=[_obs_test_vec(x) for x in split(s,';')]
 # Ragged input has no matrix representation; a nested vector must be rejected by the API.
 all(length(row)==length(rows[1]) for row in rows) || return rows
 return permutedims(hcat(rows...))
end
_ae_test_flat(x::AbstractMatrix)=vec(permutedims(x))
_ae_test_flat(x::AbstractVector)=x
@testset "ageing error" begin
 for r in _obs_test_rows("ageing_error.csv")
  routine=r[2];fn=getproperty(CSTAR,Symbol(routine))
  args=routine=="ageing_error_normal" ? [_obs_test_vec(x) for x in r[6:8]] : routine=="validate_ageing_error" ? [_ae_test_mat(r[4])] : routine=="compose_ageing_error" ? [_ae_test_mat(r[4]),_ae_test_mat(r[5])] : [_obs_test_vec(r[3]),_ae_test_mat(r[4])]
  if r[9]=="error"
   @test_throws ArgumentError fn(args...)
  else
   v=fn(args...);_obs_test_close(_ae_test_flat(v),_obs_test_vec(replace(r[9],';'=>'|')),1e-323)
   if v isa AbstractMatrix
    @test all(0 .<=v.<=1) && all(abs.(sum(v;dims=2).-1).<1e-12)
   end
  end
 end
 e=[.8 .2 0;.1 .8 .1;0 .3 .7];b=[1 0;1 0;0 1];c=[.7 .3;.2 .8];n=[100,50,20]
 _obs_test_close(apply_ageing_error(n,e),[85,66,19]);_obs_test_close(sum(apply_ageing_error(n,e)),sum(n))
 _obs_test_close(apply_ageing_error(n,compose_ageing_error(e,b)),apply_ageing_error(apply_ageing_error(n,e),b))
 _obs_test_close(_ae_test_flat(compose_ageing_error(compose_ageing_error(e,b),c)),_ae_test_flat(compose_ageing_error(e,compose_ageing_error(b,c))))
 _obs_test_close(observed_age_composition(n,e),age_composition(apply_ageing_error(n,e)))
 _obs_test_close(observed_age_composition(n,e),observed_age_composition(n.*100,e))
 _obs_test_close(observed_age_composition([1e308,1e308],ones(2,1)),[1])
 m=ageing_error_normal([1,2,3],[.5,1,0],[-Inf,1.5,2.5,Inf])
 _obs_test_close(_ae_test_flat(m),_ae_test_flat(ageing_error_normal([11,12,13],[.5,1,0],[-Inf,11.5,12.5,Inf])))
 _obs_test_close(_ae_test_flat(m),_ae_test_flat(ageing_error_normal([10,20,30],[5,10,0],[-Inf,15,25,Inf])))
 @test_throws ArgumentError validate_ageing_error(permutedims(e))
 copied=validate_ageing_error(e);copied[1,1]=0;@test e[1,1]==.8 && n[1]==100
 for bad in (true,im,"1",nothing)
  @test_throws ArgumentError apply_ageing_error([bad],ones(1,1))
  @test_throws ArgumentError validate_ageing_error(fill(bad,1,1))
  @test_throws ArgumentError ageing_error_normal([bad],[1],[-Inf,Inf])
 end
end
