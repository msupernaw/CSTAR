using CSTAR, Test
@testset "estimation" begin
 for r in _obs_test_rows("estimation_transforms.csv")
  args=r[3]=="~" ? [parse(Float64,r[2])] : parse.(Float64,r[2:4]);fn=getproperty(CSTAR,Symbol(r[1]))
  if r[5]=="error"
   @test_throws ArgumentError fn(args...)
  else
   _obs_test_close(fn(args...),parse(Float64,r[5]),1e-323)
  end
 end
 for r in _obs_test_rows("estimation_objectives.csv")
  labels=r[2]=="~" ? String[] : split(r[2],'|');terms=_obs_test_vec(r[3]);weights=r[4]=="default" ? nothing : _obs_test_vec(r[4])
  if r[6]=="error"
   @test_throws ArgumentError assemble_objective(labels,terms,weights)
  else
   v=assemble_objective(labels,terms,weights);@test v.names==labels
   _obs_test_close(v.contributions,terms);_obs_test_close(v.weights,weights===nothing ? ones(length(labels)) : weights)
   _obs_test_close(v.weighted_contributions,_obs_test_vec(r[5]),1e-323);_obs_test_close(v.total,parse(Float64,r[6]),1e-323)
  end
 end
 for u in (-5,-1,0,1,5)
  _obs_test_close(inverse_positive_transform(positive_transform(u)),u)
  _obs_test_close(inverse_bounded_transform(bounded_transform(u,-2,5),-2,5),u)
  h=1e-5;d=(bounded_transform(u+h,-2,5)-bounded_transform(u-h,-2,5))/(2*h)
  _obs_test_close(log(d),bounded_log_jacobian(u,-2,5),1e-8)
  d=(positive_transform(u+h)-positive_transform(u-h))/(2*h);_obs_test_close(log(d),positive_log_jacobian(u),1e-8)
 end
 _obs_test_close(inverse_bounded_transform(prevfloat(1.0),0,1),36.736800569677101,1e-12)
 labels=["survey","ages"];terms=[-2,5];weights=[1,.5];v=assemble_objective(labels,terms,weights)
 _obs_test_close(v.total,.5);v.names[1]="changed";v.contributions[1]=999;v.weights[1]=999
 @test labels==["survey","ages"] && terms==[-2,5] && weights==[1,.5]
 for bad in (true,[],im,"1",nothing)
  @test_throws ArgumentError positive_transform(bad)
  @test_throws ArgumentError bounded_transform(0,bad,1)
  @test_throws ArgumentError assemble_objective(["a"],[bad])
 end
end
