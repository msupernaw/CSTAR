#ifndef CSTAR_POPULATION_HPP
#define CSTAR_POPULATION_HPP
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <vector>

namespace cstar::population {
using Vector=std::vector<double>;
using Matrix=std::vector<Vector>;
namespace detail {
inline void check(bool condition) {
    if (!condition) throw std::invalid_argument("Input or result outside the population model domain");
}
inline void scalar(std::initializer_list<double> values) {
    for (double x : values) check(std::isfinite(x) && x >= 0);
}
inline void vector(const Vector& values,bool empty=false) {
    check(empty || !values.empty()); for (double x : values) scalar({x});
}
inline void matrix(const Matrix& values,std::size_t columns=0) {
    if (!values.empty() && columns == 0) columns=values.front().size();
    for (const auto& row : values) {vector(row);check(row.size() == columns);}
}
inline double sum(const Vector& values) {
    long double total=0;for (double x : values) total += x;
    double value=static_cast<double>(total);check(std::isfinite(value));return value;
}
inline double exponential(double x) {double value=std::exp(x);check(std::isfinite(value));return value;}
inline double logsum(const Vector& terms) {
    Vector valid;for (double x : terms) if (x != -std::numeric_limits<double>::infinity()) valid.push_back(x);
    if (valid.empty()) return 0;
    double maximum=*std::max_element(valid.begin(),valid.end());
    Vector scaled;for (double x : valid) scaled.push_back(std::exp(x-maximum));
    return exponential(maximum+std::log(sum(scaled)));
}
inline void catch_inputs(double numbers,double fishing,double total,double dt) {
    scalar({numbers,fishing,total,dt});check(fishing <= total);
}
inline double loss_log(double numbers,double rate,double total,double dt) {
    if (numbers == 0 || rate == 0 || dt == 0) return -std::numeric_limits<double>::infinity();
    double u=total*dt,value;
    if (u < 1e-8) {
        double correction=std::log1p(-u/2+u*u/6-u*u*u/24);
        value=std::log(numbers)+std::log(rate)+std::log(dt)+correction;
    } else value=std::log(numbers)+(std::log(rate)-std::log(total))+std::log(-std::expm1(-u));
    return std::min(std::log(numbers),value);
}
}

/// M plus all fleet F rates; an empty fleet vector is valid.
inline double total_mortality(double natural,const Vector& fishing_rates) {
    detail::scalar({natural});detail::vector(fishing_rates,true);
    Vector terms=fishing_rates;terms.push_back(natural);return detail::sum(terms);
}
/// N exp(-Z*time), avoiding premature underflow of the survival probability.
inline double survivors_at_time(double numbers,double total,double time) {
    detail::scalar({numbers,total,time});
    if (numbers == 0 || total == 0 || time == 0) return numbers;
    return std::min(numbers,detail::exponential(std::log(numbers)-total*time));
}
/// N F/Z (1-exp(-Z*dt)); require 0 <= F <= Z. Zero Z implies zero catch.
inline double baranov_catch_numbers(double numbers,double fishing,double total,double dt) {
    detail::catch_inputs(numbers,fishing,total,dt);
    return std::min(numbers,detail::exponential(detail::loss_log(numbers,fishing,total,dt)));
}
/// Catch in weight units; evaluated jointly in log space to preserve small products.
inline double baranov_catch_biomass(double numbers,double weight,double fishing,double total,double dt) {
    detail::scalar({weight});detail::catch_inputs(numbers,fishing,total,dt);
    if (weight == 0) return 0;
    return detail::exponential(detail::loss_log(numbers,fishing,total,dt)+std::log(weight));
}
struct MortalityPartition {
    double total_mortality,survivors,natural_deaths;
    Vector fleet_catch_numbers;
};
/// Competing natural and fleet deaths and survivors over an arbitrary nonnegative duration.
inline MortalityPartition mortality_partition(double numbers,double natural,const Vector& fishing_rates,double dt) {
    detail::scalar({numbers,natural,dt});detail::vector(fishing_rates,true);
    double total=total_mortality(natural,fishing_rates);
    Vector catches;for (double f : fishing_rates) catches.push_back(baranov_catch_numbers(numbers,f,total,dt));
    return {total,survivors_at_time(numbers,total,dt),baranov_catch_numbers(numbers,natural,total,dt),catches};
}
/// F[fleet][age] = fleet rate * relative selectivity; no normalization is implicit.
inline Matrix fishing_mortality_at_age(const Vector& fleet_rates,const Matrix& selectivity) {
    detail::vector(fleet_rates,true);detail::matrix(selectivity);detail::check(fleet_rates.size() == selectivity.size());
    Matrix result=selectivity;
    for (std::size_t f=0;f<result.size();++f) for (double& x : result[f]) {
        x *= fleet_rates[f];detail::check(std::isfinite(x));
    }
    return result;
}
/// One annual age shift. Recruitment enters at next boundary; retain terminal survivors if plus_group.
inline Vector advance_numbers_at_age(const Vector& numbers,const Vector& total,double recruitment,bool plus_group=true) {
    detail::vector(numbers);detail::vector(total);detail::scalar({recruitment});detail::check(numbers.size() == total.size());
    Vector result(numbers.size(),0);result[0]=recruitment;
    for (std::size_t a=1;a<numbers.size();++a) result[a]=survivors_at_time(numbers[a-1],total[a-1],1);
    if (plus_group) result.back()=detail::sum({result.back(),survivors_at_time(numbers.back(),total.back(),1)});
    return result;
}
/// Sum numbers times weight across age classes, with explicit consistent weight units.
inline double population_biomass(const Vector& numbers,const Vector& weights) {
    detail::vector(numbers);detail::vector(weights);detail::check(numbers.size() == weights.size());
    Vector terms;
    for (std::size_t a=0;a<numbers.size();++a) if (numbers[a] > 0 && weights[a] > 0)
        terms.push_back(std::log(numbers[a])+std::log(weights[a]));
    return detail::logsum(terms);
}
/// Mature biomass at spawn_time in [0,1]; global female_fraction in [0,1].
inline double spawning_biomass(const Vector& numbers,const Vector& weights,const Vector& maturity,
                               const Vector& total,double spawn_time,double female_fraction=1) {
    detail::vector(numbers);detail::vector(weights);detail::vector(maturity);detail::vector(total);
    detail::scalar({spawn_time,female_fraction});
    detail::check(numbers.size() == weights.size() && numbers.size() == maturity.size() && numbers.size() == total.size());
    detail::check(spawn_time <= 1 && female_fraction <= 1);
    for (double m : maturity) detail::check(m <= 1);
    if (female_fraction == 0) return 0;
    Vector terms;
    for (std::size_t a=0;a<numbers.size();++a) if (numbers[a] > 0 && weights[a] > 0 && maturity[a] > 0)
        terms.push_back(std::log(numbers[a])+std::log(weights[a])+std::log(maturity[a])+std::log(female_fraction)-total[a]*spawn_time);
    return detail::logsum(terms);
}
struct AnnualPopulationResult {
    Vector numbers_at_start,total_mortality,survivors,natural_deaths;
    Matrix catch_numbers,catch_biomass;
    double total_catch_numbers,total_catch_biomass,biomass_start,spawning_biomass,terminal_outflow;
    Vector numbers_next;
    double recruitment;
};
/// Annual competing mortality, catches, summaries and ageing. Matrix rows=fleets, columns=ages.
inline AnnualPopulationResult annual_population_step(const Vector& numbers,const Vector& natural,const Matrix& fishing,
    const Vector& weights,const Vector& maturity,double recruitment,double spawn_time=0,double female_fraction=1,bool plus_group=true) {
    detail::vector(numbers);detail::vector(natural);detail::vector(weights);detail::vector(maturity);
    std::size_t ages=numbers.size();
    detail::check(natural.size() == ages && weights.size() == ages && maturity.size() == ages);
    detail::matrix(fishing,ages);detail::scalar({recruitment,spawn_time,female_fraction});
    detail::check(spawn_time <= 1 && female_fraction <= 1);for (double m : maturity) detail::check(m <= 1);
    AnnualPopulationResult result;
    result.numbers_at_start=numbers;result.recruitment=recruitment;
    result.catch_numbers=Matrix(fishing.size(),Vector(ages));result.catch_biomass=result.catch_numbers;
    Vector all_counts,all_biomass;
    for (std::size_t a=0;a<ages;++a) {
        Vector fleets;for (const auto& row : fishing) fleets.push_back(row[a]);
        double z=total_mortality(natural[a],fleets);result.total_mortality.push_back(z);
        result.survivors.push_back(survivors_at_time(numbers[a],z,1));
        result.natural_deaths.push_back(baranov_catch_numbers(numbers[a],natural[a],z,1));
        for (std::size_t f=0;f<fishing.size();++f) {
            result.catch_numbers[f][a]=baranov_catch_numbers(numbers[a],fishing[f][a],z,1);
            result.catch_biomass[f][a]=baranov_catch_biomass(numbers[a],weights[a],fishing[f][a],z,1);
            all_counts.push_back(result.catch_numbers[f][a]);all_biomass.push_back(result.catch_biomass[f][a]);
        }
    }
    result.total_catch_numbers=detail::sum(all_counts);result.total_catch_biomass=detail::sum(all_biomass);
    result.biomass_start=population_biomass(numbers,weights);
    result.spawning_biomass=spawning_biomass(numbers,weights,maturity,result.total_mortality,spawn_time,female_fraction);
    result.terminal_outflow=plus_group ? 0 : result.survivors.back();
    result.numbers_next=advance_numbers_at_age(numbers,result.total_mortality,recruitment,plus_group);
    return result;
}
struct PopulationProjection {Matrix numbers;std::vector<AnnualPopulationResult> years;};
/// Fixed biology/F, supplied next-boundary recruitments; rows of numbers are annual boundaries.
inline PopulationProjection project_population(const Vector& numbers,const Vector& natural,const Matrix& fishing,
    const Vector& weights,const Vector& maturity,const Vector& recruitments,double spawn_time=0,double female_fraction=1,bool plus_group=true) {
    detail::vector(numbers);detail::vector(recruitments);
    PopulationProjection result;result.numbers.push_back(numbers);Vector current=numbers;
    for (double recruitment : recruitments) {
        auto step=annual_population_step(current,natural,fishing,weights,maturity,recruitment,spawn_time,female_fraction,plus_group);
        current=step.numbers_next;result.numbers.push_back(current);result.years.push_back(step);
    }
    return result;
}
}
#endif
