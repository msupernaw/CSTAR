#ifndef CSTAR_PER_RECRUIT_HPP
#define CSTAR_PER_RECRUIT_HPP
#include <cstar/population.hpp>
#include <string>

namespace cstar::per_recruit {
using Vector=population::Vector;
using Matrix=population::Matrix;
namespace detail {
using population::detail::check;
using population::detail::vector;
using population::detail::matrix;
using population::detail::scalar;
using population::detail::exponential;
using population::detail::sum;
inline Vector equilibrium_logs(const Vector& total,bool plus_group) {
    if (plus_group) check(total.back() > 0);
    Vector logs(1,0);
    for (std::size_t a=1;a<total.size();++a) logs.push_back(logs.back()-total[a-1]);
    if (plus_group) logs.back()-=std::log(-std::expm1(-total.back()));
    return logs;
}
inline double logtotal(const Vector& terms) {
    Vector valid;for (double x : terms) if (x != -std::numeric_limits<double>::infinity()) valid.push_back(x);
    if (valid.empty()) return -std::numeric_limits<double>::infinity();
    double peak=*std::max_element(valid.begin(),valid.end());Vector scaled;
    for (double x : valid) scaled.push_back(std::exp(x-peak));
    return peak+std::log(sum(scaled));
}
struct Model {Vector natural,weights,maturity,total,logs,numbers;Matrix fishing;double log_spawning;};
inline Model model(const Vector& natural,const Matrix& fishing,const Vector& weights,const Vector& maturity,
                   double spawn_time,double female_fraction,bool plus_group) {
    vector(natural);vector(weights);vector(maturity);matrix(fishing,natural.size());
    check(natural.size() == weights.size() && natural.size() == maturity.size());
    scalar({spawn_time,female_fraction});check(spawn_time <= 1 && female_fraction <= 1);
    for (double m : maturity) check(m <= 1);
    Model result;result.natural=natural;result.weights=weights;result.maturity=maturity;result.fishing=fishing;
    for (std::size_t a=0;a<natural.size();++a) {
        Vector rates;for (const auto& row : fishing) rates.push_back(row[a]);
        result.total.push_back(population::total_mortality(natural[a],rates));
    }
    result.logs=equilibrium_logs(result.total,plus_group);Vector terms;
    for (std::size_t a=0;a<natural.size();++a) {
        result.numbers.push_back(exponential(result.logs[a]));
        if (weights[a] > 0 && maturity[a] > 0 && female_fraction > 0)
            terms.push_back(result.logs[a]+std::log(weights[a])+std::log(maturity[a])+std::log(female_fraction)-result.total[a]*spawn_time);
    }
    result.log_spawning=logtotal(terms);return result;
}
inline double baseline(const Vector& natural,const Vector& weights,const Vector& maturity,
                       double spawn_time,double female_fraction,bool plus_group) {
    auto value=model(natural,{},weights,maturity,spawn_time,female_fraction,plus_group);
    check(exponential(value.log_spawning) > 0);return value.log_spawning;
}
inline double ratio(double value,double base) {return std::min(1.0,exponential(value-base));}
struct Mix {Vector natural,shares,weights,maturity;Matrix selectivity;double baseline;};
inline Mix mix(const Vector& natural,const Matrix& selectivity,const Vector& shares,const Vector& weights,const Vector& maturity,
               double spawn_time,double female_fraction,bool plus_group) {
    vector(natural);vector(weights);vector(maturity);vector(shares);matrix(selectivity,natural.size());
    check(shares.size() == selectivity.size() && std::abs(sum(shares)-1) <= 1e-12);
    return {natural,shares,weights,maturity,selectivity,baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group)};
}
inline Matrix fishing(double level,const Matrix& selectivity,const Vector& shares) {
    Matrix result=selectivity;
    for (std::size_t f=0;f<result.size();++f) for (double& s : result[f])
        s=level > 0 && shares[f] > 0 && s > 0 ? exponential(std::log(level)+std::log(shares[f])+std::log(s)) : 0;
    return result;
}
}
struct PerRecruitResult {
    Vector numbers_per_recruit,total_mortality,survivors_per_recruit,natural_deaths_per_recruit;
    Matrix catch_numbers_per_recruit,yield_per_recruit;
    Vector fleet_catch_numbers_per_recruit,fleet_yield_per_recruit;
    double total_catch_numbers_per_recruit,total_yield_per_recruit,biomass_per_recruit,
           spawning_biomass_per_recruit,terminal_outflow_per_recruit;
};
namespace detail {
inline PerRecruitResult summary(const Model& model,bool plus_group) {
    PerRecruitResult result;result.numbers_per_recruit=model.numbers;result.total_mortality=model.total;
    Vector catches,yields,biomass;
    for (std::size_t a=0;a<model.logs.size();++a) {
        result.survivors_per_recruit.push_back(exponential(model.logs[a]-model.total[a]));
        result.natural_deaths_per_recruit.push_back(exponential(model.logs[a]+population::detail::loss_log(1,model.natural[a],model.total[a],1)));
        if (model.weights[a] > 0) biomass.push_back(model.logs[a]+std::log(model.weights[a]));
    }
    for (const auto& row : model.fishing) {
        Vector catch_logs,yield_logs,counts,masses;
        for (std::size_t a=0;a<row.size();++a) {
            double c=model.logs[a]+population::detail::loss_log(1,row[a],model.total[a],1);
            double y=model.weights[a] > 0 ? c+std::log(model.weights[a]) : -std::numeric_limits<double>::infinity();
            catch_logs.push_back(c);yield_logs.push_back(y);counts.push_back(exponential(c));masses.push_back(exponential(y));
        }
        result.catch_numbers_per_recruit.push_back(counts);result.yield_per_recruit.push_back(masses);
        result.fleet_catch_numbers_per_recruit.push_back(exponential(logtotal(catch_logs)));
        result.fleet_yield_per_recruit.push_back(exponential(logtotal(yield_logs)));
        catches.insert(catches.end(),catch_logs.begin(),catch_logs.end());yields.insert(yields.end(),yield_logs.begin(),yield_logs.end());
    }
    result.total_catch_numbers_per_recruit=exponential(logtotal(catches));result.total_yield_per_recruit=exponential(logtotal(yields));
    result.biomass_per_recruit=exponential(logtotal(biomass));result.spawning_biomass_per_recruit=exponential(model.log_spawning);
    result.terminal_outflow_per_recruit=plus_group ? 0 : exponential(model.logs.back()-model.total.back());
    return result;
}
}
/// Equilibrium start-of-year numbers per annual recruit; a terminal plus group requires positive Z.
inline Vector equilibrium_numbers_per_recruit(const Vector& total,bool plus_group=true) {
    detail::vector(total);Vector result;for (double x : detail::equilibrium_logs(total,plus_group)) result.push_back(detail::exponential(x));return result;
}
/// Fixed biology/F, annual unit recruitment, fleet-specific catches and yields; see specs/per_recruit.md.
inline PerRecruitResult per_recruit(const Vector& natural,const Matrix& fishing,const Vector& weights,const Vector& maturity,
                                   double spawn_time=0,double female_fraction=1,bool plus_group=true) {
    return detail::summary(detail::model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group),plus_group);
}
/// Fractional SPR; requires finite positive unfished spawning biomass per recruit.
inline double spawning_potential_ratio(const Vector& natural,const Matrix& fishing,const Vector& weights,const Vector& maturity,
                                      double spawn_time=0,double female_fraction=1,bool plus_group=true) {
    double base=detail::baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group);
    return detail::ratio(detail::model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group).log_spawning,base);
}
struct SprCurve {Vector fishing_levels,spr,spawning_biomass_per_recruit,total_yield_per_recruit;Matrix fleet_yield_per_recruit;};
/// Ordered user grid, fixed fleet shares summing to one, no implicit selectivity normalization.
inline SprCurve spr_curve(const Vector& natural,const Matrix& selectivity,const Vector& fleet_shares,const Vector& fishing_levels,
                          const Vector& weights,const Vector& maturity,double spawn_time=0,double female_fraction=1,bool plus_group=true) {
    auto mix=detail::mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group);
    detail::vector(fishing_levels);SprCurve result;result.fishing_levels=fishing_levels;
    for (double level : fishing_levels) {
        auto model=detail::model(natural,detail::fishing(level,selectivity,fleet_shares),weights,maturity,spawn_time,female_fraction,plus_group);
        auto value=detail::summary(model,plus_group);result.spr.push_back(detail::ratio(model.log_spawning,mix.baseline));
        result.spawning_biomass_per_recruit.push_back(value.spawning_biomass_per_recruit);
        result.total_yield_per_recruit.push_back(value.total_yield_per_recruit);result.fleet_yield_per_recruit.push_back(value.fleet_yield_per_recruit);
    }
    return result;
}
struct SprTargetResult {
    double fishing_level,spr,target,residual;int iterations,evaluations;
    double lower,upper,spr_lower,spr_upper;bool converged;std::string status;
};
/// Bounded bisection; convergence requires absolute SPR residual tolerance, not merely narrow F bounds.
inline SprTargetResult solve_spr_target(const Vector& natural,const Matrix& selectivity,const Vector& fleet_shares,
    const Vector& weights,const Vector& maturity,double target,double fishing_lower=0,double fishing_upper=10,
    double spawn_time=0,double female_fraction=1,bool plus_group=true,double spr_tolerance=1e-10,double fishing_tolerance=1e-10,int max_iterations=200) {
    detail::scalar({target,fishing_lower,fishing_upper,spr_tolerance,fishing_tolerance});
    detail::check(target > 0 && target <= 1 && fishing_upper > fishing_lower && spr_tolerance > 0 && spr_tolerance < 1 && fishing_tolerance > 0 && max_iterations > 0);
    auto mix=detail::mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group);
    auto evaluate=[&](double f) {return detail::ratio(detail::model(natural,detail::fishing(f,selectivity,fleet_shares),weights,maturity,spawn_time,female_fraction,plus_group).log_spawning,mix.baseline);};
    double lo=fishing_lower,hi=fishing_upper,ls=evaluate(lo),hs=evaluate(hi);int evaluations=2;
    auto result=[&](const std::string& status,int iterations,double level,double value) {
        return SprTargetResult{level,value,target,value-target,iterations,evaluations,lo,hi,ls,hs,status == "converged",status};
    };
    auto best=[&](const std::string& status,int iterations) {
        return std::abs(ls-target) <= std::abs(hs-target) ? result(status,iterations,lo,ls) : result(status,iterations,hi,hs);
    };
    if (std::abs(ls-target) <= spr_tolerance) return result("converged",0,lo,ls);
    if (std::abs(hs-target) <= spr_tolerance) return result("converged",0,hi,hs);
    if (ls < target || hs > target) return best("not_bracketed",0);
    for (int iteration=1;iteration<=max_iterations;++iteration) {
        double middle=lo+(hi-lo)/2;
        if (hi-lo <= fishing_tolerance*std::max({1.0,lo,hi}) || middle == lo || middle == hi) return best("fishing_tolerance",iteration-1);
        double value=evaluate(middle);++evaluations;
        if (std::abs(value-target) <= spr_tolerance) return result("converged",iteration,middle,value);
        if (value > target) {lo=middle;ls=value;} else {hi=middle;hs=value;}
    }
    return best("max_iterations",max_iterations);
}
}
#endif
