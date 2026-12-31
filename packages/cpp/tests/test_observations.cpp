#include <cstar/observations.hpp>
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

std::map<std::string,Vector> fields(const obs::SurveyIndex& r){return {{"survey_time",{r.survey_time}},{"catchability",{r.catchability}},{"numbers_at_survey",r.numbers_at_survey},{"vulnerable_numbers_at_age",r.vulnerable_numbers_at_age},{"index_at_age",r.index_at_age},{"expected_index",{r.expected_index}}};}
std::map<std::string,Vector> fields(const obs::MultinomialResiduals& r){return {{"sample_size",{r.sample_size}},{"probabilities",r.probabilities},{"observed_proportions",r.observed_proportions},{"expected_counts",r.expected_counts},{"raw_residuals",r.raw_residuals},{"pearson_residuals",r.pearson_residuals},{"standardized_residuals",r.standardized_residuals}};}
int main(int argc,char**argv){
 check(argc==2);std::string root=argv[1];
 for(const auto&r:rows(root,"observations_scalar.csv")){
  auto f=[&](){double a=number(r[1]),b=number(r[2]),s=number(r[3]);if(r[0]=="normal_nll")return obs::normal_nll(a,b,s);if(r[0]=="normal_residual")return obs::normal_residual(a,b,s);if(r[0]=="lognormal_nll")return obs::lognormal_nll(a,b,s,r[4]);return obs::lognormal_residual(a,b,s,r[4]);};
  if(r[5]=="error")error([&](){f();});else close(f(),number(r[5]));
 }
 std::map<std::string,obs::SurveyIndex> surveys;
 for(const auto&r:rows(root,"survey_cases.csv"))surveys.emplace(r[0],obs::survey_index(vector(r[1]),vector(r[2]),vector(r[3]),vector(r[4]),number(r[5]),number(r[6]),r[7]));
 for(const auto&r:rows(root,"survey_expected.csv")){if(r[1]=="index_type")check(surveys.at(r[0]).index_type==r[2]);else close(fields(surveys.at(r[0])).at(r[1]),vector(r[2]),1e-323);}
 for(const auto&r:rows(root,"age_composition_cases.csv")){if(r[1]=="error")error([&](){obs::age_composition(vector(r[0]));});else close(obs::age_composition(vector(r[0])),vector(r[1]),1e-323);}
 std::map<std::string,obs::MultinomialResiduals> residuals;
 for(const auto&r:rows(root,"multinomial_cases.csv")){
  auto c=vector(r[1]),p=vector(r[2]);if(r[3]=="error")error([&](){obs::multinomial_nll(c,p);});else {double e=number(r[3]);close(obs::multinomial_nll(c,p),e,e>0&&e<1e-100 ? 1e-323 : 1e-10);}
  double total=0;for(double x:c)total+=x;
  if(r[4]=="yes")residuals.emplace(r[0],obs::multinomial_residuals(c,p));else if(r[4]=="error"||total==0)error([&](){obs::multinomial_residuals(c,p);});
 }
 for(const auto&r:rows(root,"multinomial_expected.csv"))close(fields(residuals.at(r[0])).at(r[1]),vector(r[2]));
 error([](){obs::survey_index({1},{0},{1},{1},2);});error([](){obs::survey_index({1},{0},{-1},{1},0);});
 error([](){obs::survey_index({1},{0,0},{1},{1},0);});error([](){obs::survey_index({1e308},{0},{1e308},{1},0,0);});
 std::cout<<"Observation references passed\n";
}
