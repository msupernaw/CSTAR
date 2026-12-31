using CSTAR, Test
function _unc_test_mat(s)
 s in ("~","") && return zeros(0,0)
 rows=[_obs_test_vec(x) for x in split(s,';')]
 all(length(r)==length(rows[1]) for r in rows) || return rows
 return permutedims(hcat(rows...))
end
_unc_test_flat(x::AbstractMatrix)=vec(permutedims(x))
_unc_test_flat(x)=x
function _unc_test_check(a,s)
 if s=="~"
  @test a===nothing
 elseif s in ("true","false")
  @test a==(s=="true")
 else
  _obs_test_close(_unc_test_flat(a),_obs_test_vec(replace(s,';'=>'|')),1e-323)
 end
end
function _unc_test_gradient(kind)
 kind=="quadratic" && return x->[4*x[1]+x[2],x[1]+3*x[2]]
 kind=="nonsymmetric" && return x->[x[1]+2*x[2],3*x[1]+x[2]]
 kind=="cubic" && return x->3 .*x.*x
 kind=="wrong" && return x->[0]
 kind=="nonfinite" && return x->fill(Inf,length(x))
 return x->zeros(length(x))
end
@testset "uncertainty" begin
 values=Dict()
 for r in _obs_test_rows("uncertainty_covariance.csv")
  args=(_unc_test_mat(r[2]),parse.(Float64,r[3:6])...)
  if r[7]=="error"
   @test_throws ArgumentError covariance_from_hessian(args...)
  else
   v=covariance_from_hessian(args...);@test v.status==r[7];values[r[1]]=v
   if v.success
    @test v.inverse_residual<=v.residual_tolerance&&v.scaled_condition<=v.condition_limit&&v.minimum_scaled_pivot>v.pivot_tolerance
   end
  end
 end
 for r in _obs_test_rows("uncertainty_covariance_expected.csv")
  if r[2]=="status"
   @test values[r[1]].status==r[3]
  else
   _unc_test_check(getproperty(values[r[1]],Symbol(r[2])),r[3])
  end
 end
 values=Dict()
 for r in _obs_test_rows("uncertainty_delta.csv")
  if r[4]=="error"
   @test_throws ArgumentError delta_method_covariance(_unc_test_mat(r[2]),_unc_test_mat(r[3]))
  else
   values[r[1]]=delta_method_covariance(_unc_test_mat(r[2]),_unc_test_mat(r[3]))
  end
 end
 for r in _obs_test_rows("uncertainty_delta_expected.csv")
  _unc_test_check(getproperty(values[r[1]],Symbol(r[2])),r[3])
 end
 for r in _obs_test_rows("uncertainty_wald.csv")
  args=(_obs_test_vec(r[2]),_obs_test_vec(r[3]),parse(Float64,r[4]))
  if r[5]=="error"
   @test_throws ArgumentError wald_intervals(args...)
  else
   v=wald_intervals(args...);_unc_test_check(v.lower,r[5]);_unc_test_check(v.upper,r[6])
  end
 end
 for r in _obs_test_rows("uncertainty_hessian.csv")
  p=_obs_test_vec(r[3]);args=(_unc_test_gradient(r[2]),p,parse(Float64,r[4]))
  if r[5]=="error"
   @test_throws ArgumentError finite_difference_hessian(args...)
  else
   v=finite_difference_hessian(args...);_obs_test_close(_unc_test_flat(v.raw_hessian),_unc_test_flat(_unc_test_mat(r[6])),1e-7);_obs_test_close(v.gradient,_obs_test_vec(r[7]));@test v.symmetry_passed==(r[5]=="valid")&&v.evaluations==2*length(p)+1
   if !v.symmetry_passed
    @test covariance_from_hessian(v.raw_hessian).status=="not_symmetric"
   end
  end
 end
 h=[4 1;1 3];r=covariance_from_hessian(h);_obs_test_close(_unc_test_flat(h*r.covariance),[1,0,0,1])
 for scale in (.01,100)
  _obs_test_close(_unc_test_flat(covariance_from_hessian(h.*scale).covariance),_unc_test_flat(r.covariance./scale))
 end
 _obs_test_close(_unc_test_flat(delta_method_covariance(r.covariance,[1 0;0 1]).covariance),_unc_test_flat(r.covariance))
 if r.inverse_residual>0
  @test covariance_from_hessian(h,1e-8,1e-12,1e12,r.inverse_residual/2).status=="inaccurate_inverse"
 end
 p=[2,-1];count=Ref(0);g=x->begin count[]+=1;v=[4*x[1]+x[2],x[1]+3*x[2]];x[1]=999;v end
 v=finite_difference_hessian(g,p);@test count[]==5&&p==[2,-1];v.hessian[1,1]=999;@test v.raw_hessian[1,1]!=999
 for bad in (true,im,"1",nothing)
  @test_throws ArgumentError covariance_from_hessian(fill(bad,1,1))
  @test_throws ArgumentError finite_difference_hessian(g,[bad])
  @test_throws ArgumentError wald_intervals([0],[bad])
 end
end
