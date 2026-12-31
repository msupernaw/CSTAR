#include <cstar/ageing_error.hpp>
namespace ae=cstar::ageing_error;
using Matrix=ae::Matrix;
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

Matrix matrix(const std::string& s){if(s=="~"||s.empty())return {};Matrix r;for(const auto& x:split(s,';'))r.push_back(vector(x));return r;}
Vector flat(const Matrix&m){Vector r;for(const auto& row:m)r.insert(r.end(),row.begin(),row.end());return r;}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];
 for(const auto&r:rows(root,"ageing_error.csv")){
  auto f=[&](){
   if(r[1]=="ageing_error_normal")return flat(ae::ageing_error_normal(vector(r[5]),vector(r[6]),vector(r[7])));
   if(r[1]=="validate_ageing_error")return flat(ae::validate_ageing_error(matrix(r[3])));
   if(r[1]=="compose_ageing_error")return flat(ae::compose_ageing_error(matrix(r[3]),matrix(r[4])));
   if(r[1]=="apply_ageing_error")return ae::apply_ageing_error(vector(r[2]),matrix(r[3]));
   return ae::observed_age_composition(vector(r[2]),matrix(r[3]));
  };
  if(r[8]=="error")error([&](){f();});else close(f(),vector(r[8]),1e-323);
 }
 Matrix e={{.8,.2,0},{.1,.8,.1},{0,.3,.7}},b={{1,0},{1,0},{0,1}},c={{.7,.3},{.2,.8}};Vector n={100,50,20};
 close(ae::apply_ageing_error(n,e),{85,66,19});double total=0;for(double x:ae::apply_ageing_error(n,e))total+=x;close(total,170);
 close(ae::apply_ageing_error(n,ae::compose_ageing_error(e,b)),ae::apply_ageing_error(ae::apply_ageing_error(n,e),b));
 close(flat(ae::compose_ageing_error(ae::compose_ageing_error(e,b),c)),flat(ae::compose_ageing_error(e,ae::compose_ageing_error(b,c))));
 close(ae::observed_age_composition(n,e),obs::age_composition(ae::apply_ageing_error(n,e)));
 close(ae::observed_age_composition(n,e),ae::observed_age_composition({10000,5000,2000},e));
 close(ae::observed_age_composition({1e308,1e308},{{1},{1}}),{1});
 double inf=std::numeric_limits<double>::infinity();auto m=ae::ageing_error_normal({1,2,3},{.5,1,0},{-inf,1.5,2.5,inf});
 close(flat(m),flat(ae::ageing_error_normal({11,12,13},{.5,1,0},{-inf,11.5,12.5,inf})));
 close(flat(m),flat(ae::ageing_error_normal({10,20,30},{5,10,0},{-inf,15,25,inf})));
 error([&](){ae::validate_ageing_error({{.8,.1,0},{.2,.8,.3},{0,.1,.7}});});
 auto copied=ae::validate_ageing_error(e);copied[0][0]=0;check(e[0][0]==.8 && n[0]==100);
 std::cout<<"Ageing-error references and properties passed\n";
}
