#include <cstar/uncertainty.hpp>
namespace unc=cstar::uncertainty;
using Matrix=unc::Matrix;
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <iostream>
#include <map>
#include <functional>
namespace obs=cstar::observations;
using Vector=obs::Vector;
void check(bool x){if(!x)throw std::runtime_error("Observation check failed");}
void close(double a,double e,double tol=1e-10){check(!std::isnan(a));check(std::isinf(e) ? a==e : std::isfinite(a)&&std::abs(a-e)<=tol+1e-12*std::abs(e));}
void close(const Vector&a,const Vector&e,double tol=1e-10){check(a.size()==e.size());for(std::size_t i=0;i<a.size();++i)close(a[i],e[i],tol);}
void error(const std::function<void()>& f){bool caught=false;try{f();}catch(const std::invalid_argument&){caught=true;}check(caught);}
std::vector<std::string> split(const std::string& text,char d){std::vector<std::string> r;std::string c;std::istringstream s(text);while(std::getline(s,c,d))r.push_back(c);return r;}
Vector vector(std::string text){if(text.empty() || text=="~")return {};std::replace(text.begin(),text.end(),';','|');Vector r;for(const auto& x:split(text,'|'))r.push_back(std::strtod(x.c_str(),nullptr));return r;}
double number(const std::string& x){return std::strtod(x.c_str(),nullptr);}
std::vector<std::vector<std::string>> rows(const std::string& root,const std::string& file){std::ifstream input(root+"/"+file);check(input.good());std::string line;std::getline(input,line);std::vector<std::vector<std::string>> r;while(std::getline(input,line))r.push_back(split(line,','));return r;}

Matrix matrix(const std::string&s){if(s=="~"||s.empty())return {};Matrix r;for(const auto&row:split(s,';'))r.push_back(vector(row));return r;}
Vector flat(const Matrix&m){Vector r;for(const auto&row:m)r.insert(r.end(),row.begin(),row.end());return r;}
std::function<Vector(const Vector&)> gradient(const std::string&kind){return [kind](const Vector&x){if(kind=="quadratic")return Vector{4*x[0]+x[1],x[0]+3*x[1]};if(kind=="nonsymmetric")return Vector{x[0]+2*x[1],3*x[0]+x[1]};if(kind=="wrong")return Vector{0};Vector g;for(double v:x)g.push_back(kind=="cubic" ? 3*v*v : kind=="nonfinite" ? std::numeric_limits<double>::infinity() : 0);return g;};}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];std::map<std::string,unc::CurvatureCovariance> values;
 for(const auto&r:rows(root,"uncertainty_covariance.csv")){auto f=[&](){return unc::covariance_from_hessian(matrix(r[1]),number(r[2]),number(r[3]),number(r[4]),number(r[5]));};if(r[6]=="error")error([&](){f();});else{auto v=f();check(v.status==r[6]);if(v.success)check(*v.inverse_residual<=v.residual_tolerance&&*v.scaled_condition<=v.condition_limit&&*v.minimum_scaled_pivot>v.pivot_tolerance);values.emplace(r[0],v);}}
 for(const auto&r:rows(root,"uncertainty_covariance_expected.csv")){const auto&v=values.at(r[0]);if(r[1]=="status")check(v.status==r[2]);else if(r[1]=="success")check(v.success==(r[2]=="true"));else if(r[2]=="~")check(!v.covariance&&!v.standard_errors&&!v.correlation);else if(r[1]=="hessian")close(flat(v.hessian),vector(r[2]));else if(r[1]=="covariance")close(flat(*v.covariance),vector(r[2]),1e-323);else if(r[1]=="standard_errors")close(*v.standard_errors,vector(r[2]),1e-323);else close(flat(*v.correlation),vector(r[2]),1e-323);}
 std::map<std::string,unc::DeltaCovariance> delta;
 for(const auto&r:rows(root,"uncertainty_delta.csv")){auto f=[&](){return unc::delta_method_covariance(matrix(r[1]),matrix(r[2]));};if(r[3]=="error")error([&](){f();});else delta.emplace(r[0],f());}
 for(const auto&r:rows(root,"uncertainty_delta_expected.csv")){const auto&v=delta.at(r[0]);close(r[1]=="covariance" ? flat(v.covariance) : r[1]=="jacobian" ? flat(v.jacobian) : v.standard_errors,vector(r[2]),1e-323);}
 for(const auto&r:rows(root,"uncertainty_wald.csv")){auto f=[&](){return unc::wald_intervals(vector(r[1]),vector(r[2]),number(r[3]));};if(r[4]=="error")error([&](){f();});else{auto v=f();close(v.lower,vector(r[4]),1e-323);close(v.upper,vector(r[5]),1e-323);}}
 for(const auto&r:rows(root,"uncertainty_hessian.csv")){auto p=vector(r[2]);auto f=[&](){return unc::finite_difference_hessian(gradient(r[1]),p,number(r[3]));};if(r[4]=="error")error([&](){f();});else{auto v=f();close(flat(v.raw_hessian),vector(r[5]),1e-7);close(v.gradient,vector(r[6]));check(v.symmetry_passed==(r[4]=="valid")&&v.evaluations==int(2*p.size()+1));if(!v.symmetry_passed)check(unc::covariance_from_hessian(v.raw_hessian).status=="not_symmetric");}}
 Matrix h={{4,1},{1,3}};auto r=unc::covariance_from_hessian(h);auto c=*r.covariance;
 for(std::size_t i=0;i<2;++i)for(std::size_t j=0;j<2;++j){double v=0;for(std::size_t k=0;k<2;++k)v+=h[i][k]*c[k][j];close(v,i==j ? 1 : 0);}
 for(double scale:{.01,100.}){auto sh=h;for(auto&row:sh)for(double&x:row)x*=scale;auto sc=*unc::covariance_from_hessian(sh).covariance;for(std::size_t i=0;i<2;++i)for(std::size_t j=0;j<2;++j)close(sc[i][j],c[i][j]/scale);}
 close(flat(unc::delta_method_covariance(c,{{1,0},{0,1}}).covariance),flat(c));if(*r.inverse_residual>0)check(unc::covariance_from_hessian(h,1e-8,1e-12,1e12,*r.inverse_residual/2).status=="inaccurate_inverse");
 int count=0;Vector p={2,-1};auto v=unc::finite_difference_hessian([&](const Vector&x){++count;return Vector{4*x[0]+x[1],x[0]+3*x[1]};},p);check(count==5&&p==Vector({2,-1}));v.hessian[0][0]=999;check(v.raw_hessian[0][0]!=999);
 std::cout<<"Uncertainty references and properties passed\n";
}
