#ifndef CSTAR_OBSERVATIONS_HPP
#define CSTAR_OBSERVATIONS_HPP
#include <cstar/population.hpp>
#include <string>

namespace cstar::observations {
using Vector=population::Vector;
namespace detail {
constexpr double half_log_2pi=0.9189385332046727417803297364056176;
constexpr double max_sample=9007199254740991.0;
inline void check(bool value){if(!value)throw std::invalid_argument("Input outside the observation model domain");}
inline void finite(std::initializer_list<double> values){for(double x:values)check(std::isfinite(x));}
inline double sum(const Vector& values){
    double total=0,correction=0;
    for(double x:values){double updated=total+x;correction+=std::abs(total)>=std::abs(x) ? (total-updated)+x : (x-updated)+total;total=updated;}
    return total+correction;
}
inline double logtotal(const Vector& terms){
    Vector valid;for(double x:terms)if(x!=-std::numeric_limits<double>::infinity())valid.push_back(x);
    if(valid.empty())return -std::numeric_limits<double>::infinity();
    double peak=*std::max_element(valid.begin(),valid.end());Vector scaled;for(double x:valid)scaled.push_back(std::exp(x-peak));
    return peak+std::log(sum(scaled));
}
struct Counts {Vector values;double n;};
inline Counts counts(const Vector& values){
    population::detail::vector(values);double n=0;
    for(double x:values){check(x==std::floor(x) && x<=max_sample && x<=max_sample-n);n+=x;}
    return {values,n};
}
struct Probabilities {Vector raw,normalized;double delta;};
inline Probabilities probabilities(const Vector& values){
    population::detail::vector(values);for(double p:values)check(p<=1);
    Vector terms=values;terms.push_back(-1);double delta=sum(terms);check(std::abs(delta)<=1e-12);
    Vector normalized;for(double p:values)normalized.push_back(p/(1+delta));return {values,normalized,delta};
}
inline double bd0(double x,double mean){
    if(x==0)return mean;
    if(std::abs(x-mean)<0.1*(x+mean)){
        double v=(x-mean)/(x+mean),square=v*v,result=(x-mean)*v,term=2*x*v;
        for(int j=1;j<=1000;++j){term*=square;double updated=result+term/(2*j+1);if(updated==result)return result;result=updated;}
        return result;
    }
    return x*(std::log(x)-std::log(mean))+mean-x;
}
inline double stirling_error(double x){
    if(x<=15)return std::lgamma(x+1)-((x+0.5)*std::log(x)-x+half_log_2pi);
    double inverse=1/x,square=inverse*inverse;
    return inverse*(1.0/12-square*(1.0/360-square*(1.0/1260-square*(1.0/1680-square*(1.0/1188-square*691/360360)))));
}
inline double scaled_residual(double difference,double variance){
    if(variance==0)return difference==0 ? 0 : std::copysign(std::numeric_limits<double>::infinity(),difference);
    return difference/std::sqrt(variance);
}
}
struct SurveyIndex {
    double survey_time,catchability;std::string index_type;
    Vector numbers_at_survey,vulnerable_numbers_at_age,index_at_age;double expected_index;
};
/// Instantaneous survey at a supplied annual time; relative selectivity and scalar q are explicit.
inline SurveyIndex survey_index(const Vector& numbers,const Vector& total,const Vector& selectivity,const Vector& weights,
                                double survey_time,double catchability=1,const std::string& index_type="numbers"){
    detail::check(index_type=="numbers" || index_type=="biomass");
    population::detail::vector(numbers);population::detail::vector(total);population::detail::vector(selectivity);population::detail::vector(weights);
    detail::check(numbers.size()==total.size() && numbers.size()==selectivity.size() && numbers.size()==weights.size());
    population::detail::scalar({survey_time,catchability});detail::check(survey_time<=1);
    SurveyIndex result;result.survey_time=survey_time;result.catchability=catchability;result.index_type=index_type;Vector index_logs;
    for(std::size_t a=0;a<numbers.size();++a){
        double l=numbers[a]>0 && selectivity[a]>0 ? std::log(numbers[a])+std::log(selectivity[a])-total[a]*survey_time : -std::numeric_limits<double>::infinity();
        double i=catchability>0 && (index_type=="numbers" || weights[a]>0) ? l+std::log(catchability)+(index_type=="biomass" ? std::log(weights[a]) : 0) : -std::numeric_limits<double>::infinity();
        result.numbers_at_survey.push_back(population::survivors_at_time(numbers[a],total[a],survey_time));
        result.vulnerable_numbers_at_age.push_back(population::detail::exponential(l));result.index_at_age.push_back(population::detail::exponential(i));index_logs.push_back(i);
    }
    result.expected_index=population::detail::exponential(detail::logtotal(index_logs));return result;
}
/// Normalize nonnegative expected age values; empty and all-zero vectors are invalid.
inline Vector age_composition(const Vector& values){
    population::detail::vector(values);double peak=*std::max_element(values.begin(),values.end());detail::check(peak>0);
    Vector result;for(double x:values)result.push_back(x/peak);double denominator=detail::sum(result);for(double& x:result)x/=denominator;return result;
}
/// Standardized signed normal residual; extremely large residuals can be infinite.
inline double normal_residual(double observed,double expected,double sd){
    detail::finite({observed,expected,sd});detail::check(sd>0);double difference=observed-expected;
    return std::isfinite(difference) ? difference/sd : observed/sd-expected/sd;
}
/// Full scalar normal negative log density, including the scale and normalizing constant.
inline double normal_nll(double observed,double expected,double sd){
    double z=normal_residual(observed,expected,sd);return std::log(sd)+detail::half_log_2pi+0.5*z*z;
}
/// Standardized log residual; expected is arithmetic mean by default or explicit median.
inline double lognormal_residual(double observed,double expected,double sdlog,const std::string& parameterization="mean"){
    detail::check(parameterization=="mean" || parameterization=="median");detail::finite({observed,expected,sdlog});detail::check(observed>0 && expected>0 && sdlog>0);
    return (std::log(observed)-std::log(expected))/sdlog+(parameterization=="mean" ? sdlog/2 : 0);
}
/// Full lognormal negative log density, including the log(observed) Jacobian.
inline double lognormal_nll(double observed,double expected,double sdlog,const std::string& parameterization="mean"){
    double z=lognormal_residual(observed,expected,sdlog,parameterization);return std::log(observed)+std::log(sdlog)+detail::half_log_2pi+0.5*z*z;
}
/// Full multinomial NLL; near-unit probabilities normalize only accepted roundoff; no pseudocounts.
inline double multinomial_nll(const Vector& counts,const Vector& probabilities){
    auto c=detail::counts(counts);auto p=detail::probabilities(probabilities);detail::check(c.values.size()==p.raw.size());
    if(c.n==0)return 0;std::vector<std::size_t> positive;
    for(std::size_t i=0;i<counts.size();++i)if(counts[i]>0){if(p.raw[i]==0)return std::numeric_limits<double>::infinity();positive.push_back(i);}
    if(positive.size()==1)return std::max(0.0,-c.n*(std::log(p.raw[positive[0]])-std::log1p(p.delta)));
    Vector deviances,logs,errors;
    for(std::size_t i=0;i<counts.size();++i)if(p.raw[i]>0)deviances.push_back(detail::bd0(counts[i],c.n*p.raw[i]));
    for(auto i:positive){logs.push_back(std::log(counts[i]));errors.push_back(detail::stirling_error(counts[i]));}
    double d=p.delta,correction=c.n*(-d*d/2+d*d*d/3-d*d*d*d/4);
    return std::max(0.0,detail::sum({detail::sum(deviances),correction,(positive.size()-1)*detail::half_log_2pi,
        0.5*(detail::sum(logs)-std::log(c.n)),detail::sum(errors)-detail::stirling_error(c.n)}));
}
struct MultinomialResiduals {
    double sample_size;Vector probabilities,observed_proportions,expected_counts,raw_residuals,pearson_residuals,standardized_residuals;
};
/// Pearson and marginally standardized diagnostics; zero-variance matches return zero, mismatches signed infinity.
inline MultinomialResiduals multinomial_residuals(const Vector& counts,const Vector& probabilities){
    auto c=detail::counts(counts);auto p=detail::probabilities(probabilities);detail::check(counts.size()==p.raw.size() && c.n>0);
    MultinomialResiduals result;result.sample_size=c.n;result.probabilities=p.normalized;
    for(std::size_t i=0;i<counts.size();++i){
        double e=c.n*p.normalized[i],d=counts[i]-e;
        result.observed_proportions.push_back(counts[i]/c.n);result.expected_counts.push_back(e);result.raw_residuals.push_back(d);
        result.pearson_residuals.push_back(detail::scaled_residual(d,e));result.standardized_residuals.push_back(detail::scaled_residual(d,e*(1-p.normalized[i])));
    }
    return result;
}
}
#endif
