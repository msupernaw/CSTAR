#include <cstar/estimation.hpp>
namespace est=cstar::estimation;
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

int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];
 for(const auto&r:rows(root,"estimation_transforms.csv")){
  auto f=[&](){double x=number(r[1]);
   if(r[0]=="positive_transform")return est::positive_transform(x);
   if(r[0]=="inverse_positive_transform")return est::inverse_positive_transform(x);
   if(r[0]=="positive_log_jacobian")return est::positive_log_jacobian(x);
   double lo=number(r[2]),hi=number(r[3]);
   if(r[0]=="bounded_transform")return est::bounded_transform(x,lo,hi);
   if(r[0]=="inverse_bounded_transform")return est::inverse_bounded_transform(x,lo,hi);
   return est::bounded_log_jacobian(x,lo,hi);
  };
  if(r[4]=="error")error([&](){f();});else close(f(),number(r[4]),1e-323);
 }
 for(const auto&r:rows(root,"estimation_objectives.csv")){
  auto names=r[1]=="~" ? std::vector<std::string>{} : split(r[1],'|');auto c=vector(r[2]);
  auto f=[&](){return r[3]=="default" ? est::assemble_objective(names,c) : est::assemble_objective(names,c,vector(r[3]));};
  if(r[5]=="error")error([&](){f();});else {
   auto v=f();check(v.names==names);close(v.contributions,c);close(v.weights,r[3]=="default" ? Vector(names.size(),1) : vector(r[3]));
   close(v.weighted_contributions,vector(r[4]),1e-323);close(v.total,number(r[5]),1e-323);
  }
 }
 for(double u:{-5.,-1.,0.,1.,5.}){
  close(est::inverse_positive_transform(est::positive_transform(u)),u);
  close(est::inverse_bounded_transform(est::bounded_transform(u,-2,5),-2,5),u);
  double h=1e-5,d=(est::bounded_transform(u+h,-2,5)-est::bounded_transform(u-h,-2,5))/(2*h);
  close(std::log(d),est::bounded_log_jacobian(u,-2,5),1e-8);
  d=(est::positive_transform(u+h)-est::positive_transform(u-h))/(2*h);close(std::log(d),est::positive_log_jacobian(u),1e-8);
 }
 close(est::inverse_bounded_transform(std::nextafter(1.0,0.0),0,1),36.736800569677101,1e-12);
 std::vector<std::string> names={"survey","ages"};Vector c={-2,5},w={1,.5};auto v=est::assemble_objective(names,c,w);close(v.total,.5);
 v.names[0]="changed";v.contributions[0]=999;v.weights[0]=999;check(names[0]=="survey"&&c[0]==-2&&w[0]==1);
 std::cout<<"Estimation references and properties passed\n";
}
