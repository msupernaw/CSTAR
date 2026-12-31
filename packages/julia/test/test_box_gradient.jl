using CSTAR, Test
@testset "box gradient diagnostics" begin
 results=Dict()
 for r in _obs_test_rows("box_gradient_cases.csv")
  args=([_obs_test_vec(s) for s in r[2:5]]...,parse(Float64,r[6]))
  if r[7]=="error"
   @test_throws ArgumentError box_gradient_diagnostics(args...)
  else
   results[r[1]]=box_gradient_diagnostics(args...)
  end
 end
 for r in _obs_test_rows("box_gradient_expected.csv")
  value=getproperty(results[r[1]],Symbol(r[2]));values=value isa AbstractVector ? value : [value];e=split(r[3],'|')
  @test values==(all(s->s in ("true","false"),e) ? e.=="true" : _obs_test_vec(r[3]))
 end
 for target in (-2,0,.25,.5,1,3),x in (0,.25,.5,.75,1)
  r=box_gradient_diagnostics([x],[2*(x-target)],[0],[1],0)
  @test r.stationary==(x==clamp(target,0,1))
  @test r.kkt_inf_norm<=r.gradient_inf_norm
  if !r.stationary
   next_x=x-sign(r.kkt_gradient[1])*1e-6
   @test 0<=next_x<=1
   @test (next_x-target)^2<(x-target)^2
  end
 end
 p=[0,1,2];g=[2,-4,-4];lo=[0,-2,2];hi=[2,1,2];r=box_gradient_diagnostics(p,g,lo,hi,0)
 @test r.stationary && r.gradient_inf_norm==4
 r.parameters[1]=99;r.gradient[1]=99;r.lower[1]=99;r.upper[1]=99
 @test (p,g,lo,hi)==([0,1,2],[2,-4,-4],[0,-2,2],[2,1,2])
 for i in 1:4
  args=Any[[0],[0],[-1],[1]];args[i]=[true]
  @test_throws ArgumentError box_gradient_diagnostics(args...)
 end
 @test_throws ArgumentError box_gradient_diagnostics([0],[0],[-1],[1],true)
end
