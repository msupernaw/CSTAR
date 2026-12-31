#ifndef CSTAR_UNCERTAINTY_HPP
#define CSTAR_UNCERTAINTY_HPP
#include <cstar/fit_diagnostics.hpp>
namespace cstar::uncertainty {
using Vector=observations::Vector;using Matrix=population::Matrix;
namespace detail {
inline void matrix(const Matrix&a){observations::detail::check(!a.empty());for(const auto&r:a){fit_diagnostics::detail::vector(r);observations::detail::check(r.size()==a[0].size());}}
struct Symmetric {Matrix h;double asym;bool passed;};
inline Symmetric symmetric(const Matrix&a,double tolerance){
 matrix(a);std::size_t n=a.size();observations::detail::check(a[0].size()==n);observations::detail::finite({tolerance});observations::detail::check(tolerance>=0&&tolerance<1);
 double scale=0,asym=0;for(const auto&r:a)for(double v:r)scale=std::max(scale,std::abs(v));Matrix h=a;
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){if(scale>0)asym=std::max(asym,std::abs(a[i][j]/scale-a[j][i]/scale));h[i][j]=a[i][j]==a[j][i] ? a[i][j] : a[i][j]/2+a[j][i]/2;}
 return {h,asym,asym<=tolerance};
}
struct Factor {Symmetric s;std::optional<double> minimum;std::string status;Matrix a,l;Vector logs;};
inline Factor factor(const Matrix&values,double tolerance,double pivot_tolerance){
 Factor f;f.s=symmetric(values,tolerance);f.status="ok";const auto&h=f.s.h;std::size_t n=h.size();
 if(!f.s.passed){f.status="not_symmetric";return f;}
 for(std::size_t i=0;i<n;++i)if(h[i][i]<=0){f.status="not_positive_definite";return f;}
 f.a=Matrix(n,Vector(n,0));f.l=Matrix(n,Vector(n,0));for(std::size_t i=0;i<n;++i)f.logs.push_back(std::log(h[i][i])/2);
 for(std::size_t i=0;i<n;++i){f.a[i][i]=1;for(std::size_t j=0;j<i;++j){double v=0;if(h[i][j]!=0){double lv=std::log(std::abs(h[i][j]))-f.logs[i]-f.logs[j];if(lv>1){f.status="not_positive_definite";return f;}v=std::copysign(std::exp(lv),h[i][j]);}f.a[i][j]=f.a[j][i]=v;}}
 double minimum=1;
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<=i;++j){Vector terms;for(std::size_t k=0;k<j;++k)terms.push_back(f.l[i][k]*f.l[j][k]);double v=f.a[i][j]-observations::detail::sum(terms);
  if(!std::isfinite(v)){f.status="not_positive_definite";return f;}
  if(i==j){minimum=std::min(minimum,v);f.minimum=minimum;if(v<0){f.status="not_positive_definite";return f;}if(v<=pivot_tolerance){f.status="near_singular";return f;}f.l[i][j]=std::sqrt(v);}else f.l[i][j]=v/f.l[j][j];
 }
 return f;
}
inline double norm(const Matrix&a){double result=0;for(const auto&row:a){double scale=0;for(double v:row)scale=std::max(scale,std::abs(v));Vector terms;if(scale>0)for(double v:row)terms.push_back(std::abs(v)/scale);result=std::max(result,scale*observations::detail::sum(terms));}return result;}
}
struct FiniteDifferenceHessian {Vector parameters,gradient;Matrix raw_hessian,hessian;Vector forward_steps,backward_steps;int evaluations;double relative_step,symmetry_tolerance,relative_asymmetry;bool symmetry_passed;};
inline FiniteDifferenceHessian finite_difference_hessian(const std::function<Vector(const Vector&)>& gradient,const Vector&parameters,double relative_step=1e-5,double symmetry_tolerance=1e-6){
 fit_diagnostics::detail::vector(parameters);observations::detail::finite({relative_step});observations::detail::check(bool(gradient)&&relative_step>0&&relative_step<=.1&&parameters.size()<=(2147483647-1)/2);
 FiniteDifferenceHessian r;r.parameters=parameters;r.gradient=gradient(Vector(parameters));fit_diagnostics::detail::vector(r.gradient);std::size_t n=parameters.size();observations::detail::check(r.gradient.size()==n);r.raw_hessian=Matrix(n,Vector(n,0));
 for(std::size_t j=0;j<n;++j){double x=parameters[j],h=relative_step*std::max(1.0,std::abs(x)),xp=x+h,xm=x-h;observations::detail::check(std::isfinite(xp)&&std::isfinite(xm)&&xm<x&&x<xp);double hf=xp-x,hb=x-xm;Vector plus=parameters,minus=parameters;plus[j]=xp;minus[j]=xm;
  auto gp=gradient(plus),gm=gradient(minus);fit_diagnostics::detail::vector(gp);fit_diagnostics::detail::vector(gm);observations::detail::check(gp.size()==n&&gm.size()==n);
  for(std::size_t i=0;i<n;++i){double sf=observations::normal_residual(gp[i],r.gradient[i],hf),sb=observations::normal_residual(r.gradient[i],gm[i],hb);observations::detail::finite({sf,sb});double v=hb/(hf+hb)*sf+hf/(hf+hb)*sb;observations::detail::finite({v});r.raw_hessian[i][j]=v;}
  r.forward_steps.push_back(hf);r.backward_steps.push_back(hb);
 }
 auto s=detail::symmetric(r.raw_hessian,symmetry_tolerance);r.hessian=s.h;r.relative_asymmetry=s.asym;r.symmetry_passed=s.passed;r.evaluations=int(2*n+1);r.relative_step=relative_step;r.symmetry_tolerance=symmetry_tolerance;return r;
}
struct CurvatureCovariance {
 Matrix hessian;double relative_asymmetry;bool symmetry_passed;std::optional<double> minimum_scaled_pivot,scaled_condition,inverse_residual;
 std::optional<Matrix> covariance;std::optional<Vector> standard_errors;std::optional<Matrix> correlation;std::string status;bool success;
 double symmetry_tolerance,pivot_tolerance,condition_limit,residual_tolerance;
};
inline CurvatureCovariance covariance_from_hessian(const Matrix&hessian,double symmetry_tolerance=1e-8,double pivot_tolerance=1e-12,double condition_limit=1e12,double residual_tolerance=1e-8){
 observations::detail::finite({pivot_tolerance,condition_limit,residual_tolerance});observations::detail::check(pivot_tolerance>=0&&pivot_tolerance<1&&condition_limit>=1&&residual_tolerance>=0);
 auto f=detail::factor(hessian,symmetry_tolerance,pivot_tolerance);CurvatureCovariance r;r.hessian=f.s.h;r.relative_asymmetry=f.s.asym;r.symmetry_passed=f.s.passed;r.minimum_scaled_pivot=f.minimum;r.status=f.status;r.success=false;
 r.symmetry_tolerance=symmetry_tolerance;r.pivot_tolerance=pivot_tolerance;r.condition_limit=condition_limit;r.residual_tolerance=residual_tolerance;if(r.status!="ok")return r;
 std::size_t n=f.a.size();Matrix inverse(n,Vector(n,0));
 for(std::size_t column=0;column<n;++column){Vector y(n,0),x(n,0);
  for(std::size_t i=0;i<n;++i){Vector terms;for(std::size_t k=0;k<i;++k)terms.push_back(f.l[i][k]*y[k]);y[i]=((i==column ? 1.0 : 0)-observations::detail::sum(terms))/f.l[i][i];}
  for(std::size_t pos=n;pos>0;--pos){std::size_t i=pos-1;Vector terms;for(std::size_t k=i+1;k<n;++k)terms.push_back(f.l[k][i]*x[k]);x[i]=(y[i]-observations::detail::sum(terms))/f.l[i][i];}
  for(std::size_t i=0;i<n;++i)inverse[i][column]=x[i];
 }
 for(const auto&row:inverse)for(double v:row)if(!std::isfinite(v)){r.status="near_singular";return r;}
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<i;++j)inverse[i][j]=inverse[j][i]=inverse[i][j]/2+inverse[j][i]/2;
 double condition=detail::norm(f.a)*detail::norm(inverse);r.scaled_condition=condition;if(!std::isfinite(condition)||condition>condition_limit){r.status="near_singular";return r;}
 double residual=0;for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){Vector terms;for(std::size_t k=0;k<n;++k)terms.push_back(f.a[i][k]*inverse[k][j]);double e=std::abs(observations::detail::sum(terms)-(i==j ? 1 : 0));residual=std::max(residual,std::isfinite(e) ? e : std::numeric_limits<double>::infinity());}r.inverse_residual=residual;
 if(!std::isfinite(residual)||residual>residual_tolerance){r.status="inaccurate_inverse";return r;}
 Matrix cov(n,Vector(n,0)),corr(n,Vector(n,0));Vector se;
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<=i;++j){double v=inverse[i][j];v=v==0 ? 0 : std::copysign(std::exp(std::log(std::abs(v))-f.logs[i]-f.logs[j]),v);if(!std::isfinite(v)||(i==j&&v<=0)){r.status="unrepresentable_covariance";return r;}cov[i][j]=cov[j][i]=v;}
 for(std::size_t i=0;i<n;++i){se.push_back(std::sqrt(cov[i][i]));for(std::size_t j=0;j<n;++j)corr[i][j]=i==j ? 1 : std::max(-1.0,std::min(1.0,inverse[i][j]/std::sqrt(inverse[i][i])/std::sqrt(inverse[j][j])));}
 r.covariance=cov;r.standard_errors=se;r.correlation=corr;r.success=true;return r;
}
struct DeltaCovariance {Matrix covariance;Vector standard_errors;Matrix jacobian;};
inline DeltaCovariance delta_method_covariance(const Matrix&covariance,const Matrix&jacobian,double symmetry_tolerance=1e-8){
 auto f=detail::factor(covariance,symmetry_tolerance,0);observations::detail::check(f.status=="ok");detail::matrix(jacobian);std::size_t n=f.l.size(),m=jacobian.size();observations::detail::check(jacobian[0].size()==n);Matrix b(m,Vector(n,0));
 for(std::size_t row=0;row<m;++row)for(std::size_t k=0;k<n;++k){Vector terms;for(std::size_t i=k;i<n;++i){double v=jacobian[row][i]*(std::exp(f.logs[i])*f.l[i][k]);observations::detail::finite({v});terms.push_back(v);}b[row][k]=observations::detail::sum(terms);observations::detail::finite({b[row][k]});}
 DeltaCovariance r;r.jacobian=jacobian;r.covariance=Matrix(m,Vector(m,0));for(std::size_t i=0;i<m;++i)for(std::size_t k=0;k<=i;++k){Vector terms;for(std::size_t j=0;j<n;++j){double v=b[i][j]*b[k][j];observations::detail::finite({v});terms.push_back(v);}double v=observations::detail::sum(terms);observations::detail::finite({v});r.covariance[i][k]=r.covariance[k][i]=v;}for(std::size_t i=0;i<m;++i)r.standard_errors.push_back(std::sqrt(r.covariance[i][i]));return r;
}
struct WaldIntervals {Vector estimates,standard_errors;double critical_value;Vector lower,upper;};
inline WaldIntervals wald_intervals(const Vector&estimates,const Vector&standard_errors,double critical_value=1.959963984540054){
 fit_diagnostics::detail::vector(estimates);population::detail::vector(standard_errors);observations::detail::finite({critical_value});observations::detail::check(estimates.size()==standard_errors.size()&&critical_value>0);WaldIntervals r;r.estimates=estimates;r.standard_errors=standard_errors;r.critical_value=critical_value;
 for(std::size_t i=0;i<estimates.size();++i){double lo=estimates[i]-critical_value*standard_errors[i],hi=estimates[i]+critical_value*standard_errors[i];observations::detail::finite({lo,hi});r.lower.push_back(lo);r.upper.push_back(hi);}return r;
}
}
#endif
