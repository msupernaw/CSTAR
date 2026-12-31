// Parametric binomial bootstrap with supplied histograms and analytic constrained refits.
#include <cstar/bootstrap.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <tuple>
namespace boot=cstar::bootstrap;
namespace obs=cstar::observations;
namespace fd=cstar::fit_diagnostics;
using Vector=obs::Vector;
using Rows=std::vector<std::vector<std::string>>;
using Key=std::pair<int,int>;
void check(bool x,const std::string&message){if(!x)throw std::runtime_error(message);}
Rows rows(const std::string&root,const std::string&file){std::ifstream in(root+"/"+file);check(in.good(),"Missing bootstrap fixture: "+file);std::string line;std::getline(in,line);Rows result;while(std::getline(in,line)){std::istringstream stream(line);std::vector<std::string> row;std::string cell;while(std::getline(stream,cell,','))row.push_back(cell);result.push_back(row);}return result;}
double score(int n,int k,double p){return obs::multinomial_nll({double(k),double(n-k)},{p,1-p});}
std::pair<double,bool> fit(int n,int k){double p=double(k)/n,cost=score(n,k,p),g=k==0 ? n : k==n ? -n : -k/p+(n-k)/(1-p);return {p,std::isfinite(cost)&&fd::box_gradient_diagnostics({p},{g},{0},{1},1e-8).stationary};}
bool covers(double p,const Vector&b){return b[0]-1e-12<=p&&p<=b[1]+1e-12;}
struct Report {boot::BootstrapInterval report;Vector ideal;};
int main(int argc,char**argv){
 std::string root=argc>1 ? argv[1] : "tests/fixtures";
 std::map<Key,std::vector<std::pair<int,int>>> draws;for(const auto&r:rows(root,"bootstrap_binomial_draws.csv"))draws[{std::stoi(r[0]),std::stoi(r[1])}].emplace_back(std::stoi(r[2]),std::stoi(r[3]));
 std::map<std::tuple<int,int,std::string>,std::vector<std::string>> refs;for(const auto&r:rows(root,"bootstrap_binomial_expected.csv"))refs.emplace(std::make_tuple(std::stoi(r[0]),std::stoi(r[1]),r[2]),r);
 std::map<std::tuple<std::string,int,std::string>,std::vector<std::string>> decisions;for(const auto&r:rows(root,"bootstrap_coverage_membership.csv"))decisions.emplace(std::make_tuple(r[0],std::stoi(r[1]),r[2]),r);
 std::map<std::tuple<std::string,std::string,std::string>,double> expected;for(const auto&r:rows(root,"bootstrap_coverage_expected.csv"))expected.emplace(std::make_tuple(r[0],r[1],r[2]),std::stod(r[3]));
 std::map<std::pair<std::string,int>,int> outer;for(const auto&r:rows(root,"profile_coverage_counts.csv"))outer.emplace(std::make_pair(r[0],std::stoi(r[1])),std::stoi(r[2]));
 std::map<Key,std::map<std::string,Report>> cache;int attempted=0,failed=0;
 for(const auto&meta:rows(root,"bootstrap_binomial_meta.csv")){
  int n=std::stoi(meta[0]),k=std::stoi(meta[1]),b=std::stoi(meta[2]);double level=std::stod(meta[4]);auto original=fit(n,k);check(original.second,"Original analytic fit failed");double point=original.first;
  Vector estimates;std::vector<bool> flags;
  for(const auto&d:draws.at({n,k})){auto value=fit(n,d.first);check(d.second>0,"Invalid bootstrap frequency");estimates.insert(estimates.end(),d.second,value.first);flags.insert(flags.end(),d.second,value.second);}
  check(estimates.size()==static_cast<std::size_t>(b),"Bootstrap replicate accounting mismatch");
  Vector masses,mean_terms,variance_terms;for(int j=0;j<=n;++j){double mass=std::exp(-score(n,j,point));masses.push_back(mass);mean_terms.push_back(double(j)/n*mass);variance_terms.push_back(mass*std::pow(double(j)/n-point,2));}
  check(std::abs(obs::detail::sum(masses)-1)<1e-12&&std::abs(obs::detail::sum(mean_terms)-point)<1e-12&&std::abs(obs::detail::sum(variance_terms)-point*(1-point)/n)<1e-12,"Limiting bootstrap law mismatch");
  double tail=(1-level)/2;std::optional<double> qlo,qhi;Vector prefix;
  for(int j=0;j<=n;++j){prefix.push_back(masses[static_cast<std::size_t>(j)]);double cdf=obs::detail::sum(prefix);if(!qlo&&cdf>=tail)qlo=double(j)/n;if(!qhi&&cdf>=1-tail)qhi=double(j)/n;}
  check(qlo&&qhi,"Missing limiting bootstrap quantiles");std::map<std::string,Report> reports;
  for(const std::string method:{"percentile","basic"}){
   auto report=boot::bootstrap_interval(point,estimates,flags,level,method);check(report.status=="ok"&&report.successful==b&&report.failed==0,"Bootstrap fit summary failed");
   Vector ideal=method=="percentile" ? Vector{*qlo,*qhi} : Vector{point+(point-*qhi),point+(point-*qlo)};const auto&r=refs.at({n,k,method});
   Vector actual={*report.bootstrap_mean,*report.bias,*report.standard_error,*report.bias_mc_standard_error,*report.lower,*report.upper,ideal[0],ideal[1]};for(std::size_t i=0;i<actual.size();++i)check(std::abs(actual[i]-std::stod(r[i+3]))<1e-11,"Independent bootstrap summary mismatch");
   reports.emplace(method,Report{report,ideal});
  }
  cache.emplace(Key{n,k},reports);attempted+=b;failed+=b-static_cast<int>(std::count(flags.begin(),flags.end(),true));
 }
 std::cout<<std::setprecision(12);
 for(const auto&s:rows(root,"profile_coverage_scenarios.csv")){
  std::string name=s[0];int n=std::stoi(s[1]),reps=std::stoi(s[3]);double p=std::stod(s[2]),cutoff=std::stod(s[5]);
  for(const std::string method:{"percentile","basic"}){
   int covered=0,lr_count=0,total=0;Vector mass_inside,ideal_inside,lr_mass,weighted_bias;
   for(int k=0;k<=n;++k){
    const auto&item=cache.at({n,k}).at(method);const auto&report=item.report;bool inside=covers(p,{*report.lower,*report.upper}),ideal_flag=covers(p,item.ideal);const auto&r=decisions.at({name,k,method});
    check(inside==(r[3]=="true")&&ideal_flag==(r[4]=="true"),"Exact bootstrap coverage membership mismatch");
    int frequency=outer.at({name,k});double cost=score(n,k,p),mass=std::exp(-cost);bool lr_inside=cost-score(n,k,double(k)/n)<=cutoff;
    if(inside){covered+=frequency;mass_inside.push_back(mass);}if(ideal_flag)ideal_inside.push_back(mass);if(lr_inside){lr_count+=frequency;lr_mass.push_back(mass);}total+=frequency;weighted_bias.push_back(frequency*(*report.bias)/reps);
   }
   check(total==reps,"Outer replicate accounting mismatch");double exact=obs::detail::sum(mass_inside);
   std::map<std::string,double> values={{"covered_replicates",double(covered)},{"observed_coverage",double(covered)/reps},{"conditional_coverage",exact},{"limiting_coverage",obs::detail::sum(ideal_inside)},{"outer_mc_standard_error",std::sqrt(exact*(1-exact)/reps)},{"mean_estimated_bias",obs::detail::sum(weighted_bias)},{"lr_observed_coverage",double(lr_count)/reps},{"lr_exact_coverage",obs::detail::sum(lr_mass)},{"bootstrap_failed_fits",double(failed)}};
   for(const auto&v:values)check(std::abs(v.second-expected.at({name,method,v.first}))<1e-11,"Bootstrap coverage summary mismatch");
   std::cout<<name<<' '<<method<<": observed="<<values.at("observed_coverage")<<", fixed-B="<<exact<<", limiting="<<values.at("limiting_coverage")<<", LR="<<values.at("lr_exact_coverage")<<", outer_MC_SE="<<values.at("outer_mc_standard_error")<<'\n';
  }
 }
 const auto&original=cache.at({20,1}).at("percentile").report;Vector damaged=original.replicate_estimates;auto flags=original.accepted;damaged[0]=std::numeric_limits<double>::quiet_NaN();flags[0]=false;
 auto partial=boot::bootstrap_interval(original.estimate,damaged,flags),absent=boot::bootstrap_interval(original.estimate,Vector(flags.size(),std::numeric_limits<double>::quiet_NaN()),std::vector<bool>(flags.size(),false));
 check(partial.status=="partial"&&partial.failed==1&&partial.successful==static_cast<int>(flags.size())-1&&absent.status=="insufficient_success"&&!absent.lower&&absent.successful==0,"Injected failure accounting mismatch");
 check(cache.size()==122&&attempted==122*1999&&failed==0,"Bootstrap dataset accounting mismatch");std::cout<<"bootstrap attempts "<<attempted<<", failed "<<failed<<", injected failure status "<<partial.status<<'\n';
}
