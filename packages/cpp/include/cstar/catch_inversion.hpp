#ifndef CSTAR_CATCH_INVERSION_HPP
#define CSTAR_CATCH_INVERSION_HPP
#include <cstar/population.hpp>
#include <string>

namespace cstar::catch_inversion {
using Vector=population::Vector;using Matrix=population::Matrix;
namespace detail {
using population::detail::check;using population::detail::scalar;using population::detail::vector;
using population::detail::matrix;using population::detail::sum;using population::detail::exponential;
inline double logtotal(const Vector& terms) {
    Vector valid;for(double x:terms)if(x != -std::numeric_limits<double>::infinity())valid.push_back(x);
    if(valid.empty())return -std::numeric_limits<double>::infinity();
    double peak=*std::max_element(valid.begin(),valid.end());Vector scaled;
    for(double x:valid)scaled.push_back(std::exp(x-peak));
    return peak+std::log(sum(scaled));
}
struct Setup {Vector numbers,natural,shares,weights;Matrix selectivity;double dt;};
inline Setup setup(const Vector& numbers,const Vector& natural,const Matrix& selectivity,const Vector& shares,const Vector& weights,double dt) {
    vector(numbers);vector(natural);vector(weights);vector(shares);matrix(selectivity,numbers.size());scalar({dt});
    check(numbers.size()==natural.size() && numbers.size()==weights.size());
    check(shares.size()==selectivity.size() && std::abs(sum(shares)-1)<=1e-12);
    return {numbers,natural,shares,weights,selectivity,dt};
}
struct State {Matrix fishing,counts,biomass;Vector total;};
inline State state(const Setup& input,double level) {
    State result;result.fishing=input.selectivity;
    for(std::size_t f=0;f<result.fishing.size();++f)for(double& s:result.fishing[f])
        s=level>0 && input.shares[f]>0 && s>0 ? exponential(std::log(level)+std::log(input.shares[f])+std::log(s)) : 0;
    for(std::size_t a=0;a<input.numbers.size();++a) {
        Vector rates;for(const auto& row:result.fishing)rates.push_back(row[a]);
        result.total.push_back(population::total_mortality(input.natural[a],rates));
    }
    for(const auto& row:result.fishing) {
        Vector counts,biomass;
        for(std::size_t a=0;a<row.size();++a) {
            double c=population::detail::loss_log(input.numbers[a],row[a],result.total[a],input.dt);
            counts.push_back(c);biomass.push_back(input.weights[a]>0 ? c+std::log(input.weights[a]) : -std::numeric_limits<double>::infinity());
        }
        result.counts.push_back(counts);result.biomass.push_back(biomass);
    }
    return result;
}
inline double aggregate(const Matrix& logs) {
    Vector terms;for(const auto& row:logs)terms.insert(terms.end(),row.begin(),row.end());return exponential(logtotal(terms));
}
inline double limit_log(const Setup& input,const std::string& type) {
    if(input.dt==0)return -std::numeric_limits<double>::infinity();
    Vector terms;
    for(std::size_t a=0;a<input.numbers.size();++a) {
        bool active=false;
        for(std::size_t f=0;f<input.shares.size();++f)if(input.shares[f]>0 && input.selectivity[f][a]>0)active=true;
        if(active && input.numbers[a]>0 && (type=="numbers" || input.weights[a]>0))
            terms.push_back(std::log(input.numbers[a])+(type=="biomass" ? std::log(input.weights[a]) : 0));
    }
    return logtotal(terms);
}
}
struct CatchAtFishingLevel {
    double fishing_level,dt;Vector numbers_at_start;Matrix fishing_mortality;Vector total_mortality,survivors,natural_deaths;
    Matrix catch_numbers,catch_biomass;Vector fleet_catch_numbers,fleet_catch_biomass;double total_catch_numbers,total_catch_biomass;
};
namespace detail {
inline CatchAtFishingLevel summary(const Setup& input,double level,const State& state) {
    CatchAtFishingLevel result;result.fishing_level=level;result.dt=input.dt;result.numbers_at_start=input.numbers;
    result.fishing_mortality=state.fishing;result.total_mortality=state.total;
    for(std::size_t a=0;a<input.numbers.size();++a) {
        result.survivors.push_back(population::survivors_at_time(input.numbers[a],state.total[a],input.dt));
        result.natural_deaths.push_back(std::min(input.numbers[a],exponential(population::detail::loss_log(input.numbers[a],input.natural[a],state.total[a],input.dt))));
    }
    for(std::size_t f=0;f<state.counts.size();++f) {
        Vector counts,biomass;
        for(std::size_t a=0;a<input.numbers.size();++a) {
            counts.push_back(std::min(input.numbers[a],exponential(state.counts[f][a])));biomass.push_back(exponential(state.biomass[f][a]));
        }
        result.catch_numbers.push_back(counts);result.catch_biomass.push_back(biomass);
        result.fleet_catch_numbers.push_back(exponential(logtotal(state.counts[f])));
        result.fleet_catch_biomass.push_back(exponential(logtotal(state.biomass[f])));
    }
    result.total_catch_numbers=aggregate(state.counts);result.total_catch_biomass=aggregate(state.biomass);return result;
}
}
/// Fixed-abundance forward catch for F[j,a]=level*share[j]*selectivity[j,a].
inline CatchAtFishingLevel catch_at_fishing_level(const Vector& numbers,const Vector& natural,const Matrix& selectivity,
    const Vector& fleet_shares,const Vector& weights,double fishing_level,double dt=1) {
    auto input=detail::setup(numbers,natural,selectivity,fleet_shares,weights,dt);detail::scalar({fishing_level});
    return detail::summary(input,fishing_level,detail::state(input,fishing_level));
}
struct CatchCurve {Vector fishing_levels,total_catch_numbers,total_catch_biomass;Matrix fleet_catch_numbers,fleet_catch_biomass;};
/// Ordered fishing-scale grid; preserve duplicate levels and summarize both metrics by fleet.
inline CatchCurve catch_curve(const Vector& numbers,const Vector& natural,const Matrix& selectivity,const Vector& fleet_shares,
    const Vector& weights,const Vector& fishing_levels,double dt=1) {
    auto input=detail::setup(numbers,natural,selectivity,fleet_shares,weights,dt);detail::vector(fishing_levels);
    CatchCurve result;result.fishing_levels=fishing_levels;
    for(double level:fishing_levels) {
        auto value=detail::summary(input,level,detail::state(input,level));
        result.total_catch_numbers.push_back(value.total_catch_numbers);result.total_catch_biomass.push_back(value.total_catch_biomass);
        result.fleet_catch_numbers.push_back(value.fleet_catch_numbers);result.fleet_catch_biomass.push_back(value.fleet_catch_biomass);
    }
    return result;
}
struct CatchTargetResult {
    double fishing_level,achieved_catch,target;std::string catch_type;double residual,residual_tolerance;
    int iterations,evaluations;double lower,upper,catch_lower,catch_upper;bool converged;std::string status;
};
/// Bounded inversion of total numbers/biomass with physical-limit, identifiability and convergence diagnostics.
inline CatchTargetResult solve_catch_target(const Vector& numbers,const Vector& natural,const Matrix& selectivity,
    const Vector& fleet_shares,const Vector& weights,double target,const std::string& catch_type="numbers",
    double fishing_lower=0,double fishing_upper=10,double dt=1,double catch_tolerance=1e-8,double relative_tolerance=1e-10,
    double fishing_tolerance=1e-12,int max_iterations=200) {
    detail::check(catch_type=="numbers" || catch_type=="biomass");
    detail::scalar({target,fishing_lower,fishing_upper,catch_tolerance,relative_tolerance,fishing_tolerance});
    detail::check(fishing_upper>fishing_lower && relative_tolerance<1 && (catch_tolerance>0 || relative_tolerance>0) && fishing_tolerance>0 && max_iterations>0);
    double tolerance=catch_tolerance+relative_tolerance*target;detail::check(std::isfinite(tolerance));
    auto input=detail::setup(numbers,natural,selectivity,fleet_shares,weights,dt);
    auto evaluate=[&](double level) {auto s=detail::state(input,level);return detail::aggregate(catch_type=="numbers" ? s.counts : s.biomass);};
    double lo=fishing_lower,hi=fishing_upper,lc=evaluate(lo),hc=evaluate(hi);int evaluations=2;
    auto result=[&](const std::string& status,int iterations,double level,double value) {
        return CatchTargetResult{level,value,target,catch_type,value-target,tolerance,iterations,evaluations,lo,hi,lc,hc,status=="converged",status};
    };
    auto best=[&](const std::string& status,int iterations) {
        return std::abs(lc-target)<=std::abs(hc-target) ? result(status,iterations,lo,lc) : result(status,iterations,hi,hc);
    };
    double limit=detail::limit_log(input,catch_type);
    if(limit==-std::numeric_limits<double>::infinity())return best(target==0 ? "non_identifiable" : "target_above_limit",0);
    if(target>0 && std::log(target)-limit>1e-12)return best("target_above_limit",0);
    if(std::abs(lc-target)<=tolerance)return result("converged",0,lo,lc);
    if(std::abs(hc-target)<=tolerance)return result("converged",0,hi,hc);
    if(target<lc || target>hc)return best("not_bracketed",0);
    for(int iteration=1;iteration<=max_iterations;++iteration) {
        double middle=lo+(hi-lo)/2;
        if(hi-lo<=fishing_tolerance*std::max({1.0,lo,hi}) || middle==lo || middle==hi)return best("fishing_tolerance",iteration-1);
        double value=evaluate(middle);++evaluations;
        if(std::abs(value-target)<=tolerance)return result("converged",iteration,middle,value);
        if(value<target){lo=middle;lc=value;}else{hi=middle;hc=value;}
    }
    return best("max_iterations",max_iterations);
}
}
#endif
