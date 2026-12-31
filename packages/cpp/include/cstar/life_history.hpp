#ifndef CSTAR_LIFE_HISTORY_HPP
#define CSTAR_LIFE_HISTORY_HPP
#include <cstar/growth.hpp>
#include <algorithm>
#include <initializer_list>
#include <limits>
#include <string>
#include <vector>

namespace cstar::life_history {
namespace detail {
inline void require(bool condition) {
    if (!condition) throw std::invalid_argument("Input or result outside the documented domain");
}
inline void finite(std::initializer_list<double> values) {
    for (double x : values) require(std::isfinite(x));
}
inline double result(double x) { require(std::isfinite(x)); return x; }
inline double exponential(double x) { return result(std::exp(x)); }
inline double scaled_difference(double x, double y, double scale) {
    double difference = x-y;
    return std::isfinite(difference) ? scale*difference : scale*x-scale*y;
}
inline double standardize(double x, double mean, double sd) {
    double difference = x-mean;
    if (std::isfinite(x) && !std::isfinite(difference)) return x/sd-mean/sd;
    return difference/sd;
}
inline double sigmoid(double x) {
    if (x >= 0) return 1 / (1 + std::exp(-x));
    double z = std::exp(x);
    return z / (1 + z);
}
inline void bounds(double lower, double upper) {
    require(!std::isnan(lower) && !std::isnan(upper) && lower < upper);
}
inline double normal_interval(double lo, double hi) {
    auto q = [](double z) { return 0.5 * std::erfc(z / std::sqrt(2.0)); };
    if (lo >= 0) return std::max(0.0, q(lo) - q(hi));
    if (hi <= 0) return std::max(0.0, q(-hi) - q(-lo));
    return std::max(0.0, 1 - q(-lo) - q(hi));
}
}

/// Length after dt; 0 <= length <= linf, k and dt nonnegative. See specs/life_history.md.
inline double von_bertalanffy_update(double linf, double k, double length, double dt) {
    detail::finite({linf,k,length,dt});
    detail::require(linf > 0 && k >= 0 && length >= 0 && length <= linf && dt >= 0);
    return length + (linf-length) * -std::expm1(-k*dt);
}
/// Inverse growth; k > 0 and 0 <= length < linf. See specs/life_history.md.
inline double von_bertalanffy_age(double linf, double k, double t0, double length) {
    detail::finite({linf,k,t0,length});
    detail::require(linf > 0 && k > 0 && length >= 0 && length < linf);
    return detail::result(t0-std::log1p(-length/linf)/k);
}
/// Instantaneous length growth rate on the original growth domain. See specs/life_history.md.
inline double von_bertalanffy_rate(double linf, double k, double t0, double age) {
    growth::von_bertalanffy(linf,k,t0,age);
    if (k == 0) return 0;
    return detail::exponential(std::log(linf)+std::log(k)-detail::scaled_difference(age,t0,k));
}
/// Linf exp(-exp(-k(age-ti))); ti is the inflection age. See specs/life_history.md.
inline double gompertz_growth(double linf, double k, double ti, double age) {
    detail::finite({linf,k,ti,age});
    detail::require(linf > 0 && k >= 0);
    double z = k == 0 ? 0 : -detail::scaled_difference(age,ti,k);
    if (z > 709) return 0;
    return linf*std::exp(-std::exp(z));
}
/// Linf / (1 + exp(-k(age-ti))); k >= 0. See specs/life_history.md.
inline double logistic_growth(double linf, double k, double ti, double age) {
    detail::finite({linf,k,ti,age});
    detail::require(linf > 0 && k >= 0);
    return linf*detail::sigmoid(k == 0 ? 0 : detail::scaled_difference(age,ti,k));
}
/// Generalized logistic: Linf (1 + shape exp(-k(age-ti)))^(-1/shape). See specs/life_history.md.
inline double richards_growth(double linf, double k, double ti, double shape, double age) {
    detail::finite({linf,k,ti,shape,age});
    detail::require(linf > 0 && k >= 0 && shape > 0);
    double z = std::log(shape) + (k == 0 ? 0 : -detail::scaled_difference(age,ti,k));
    if (z < -36) return gompertz_growth(linf,k,ti,age);
    double softplus = std::max(z,0.0)+std::log1p(std::exp(-std::abs(z)));
    return linf*std::exp(-softplus/shape);
}
/// Schnute interpolation, including a=0 and b=0 limits; t1 <= age <= t2. See specs/life_history.md.
inline double schnute_growth(double y1, double y2, double t1, double t2, double a, double b, double age) {
    detail::finite({y1,y2,t1,t2,a,b,age});
    detail::require(y1 > 0 && y2 >= y1 && t1 < t2 && age >= t1 && age <= t2 && a >= 0);
    double span = detail::result(t2-t1);
    if (age == t1 || y1 == y2) return y1;
    if (age == t2) return y2;
    double f = (a == 0 || a*span == 0) ? (age-t1)/span : -std::expm1(-a*(age-t1))/-std::expm1(-a*span);
    if (f == 0) return y1;
    if (f == 1) return y2;
    double delta = detail::result(b*(std::log(y2)-std::log(y1)));
    double log_y;
    if (b == 0) log_y = (1-f)*std::log(y1)+f*std::log(y2);
    else if (std::abs(delta) < 1e-8) {
        double log_ratio = std::log(y2)-std::log(y1);
        log_y = std::log(y1)+f*log_ratio+0.5*f*(1-f)*delta*log_ratio;
    }
    else if (std::abs(delta) < 0.5) log_y = std::log(y1)+std::log1p(f*std::expm1(delta))/b;
    else {
        double u = std::log1p(-f), v = std::log(f)+delta, m = std::max(u,v);
        log_y = std::log(y1)+(m+std::log(std::exp(u-m)+std::exp(v-m)))/b;
    }
    return std::min(y2,std::max(y1,detail::exponential(log_y)));
}
/// Weight = coefficient * length^exponent; positive coefficient/exponent. See specs/life_history.md.
inline double length_weight(double length, double coefficient, double exponent) {
    detail::finite({length,coefficient,exponent});
    detail::require(length >= 0 && coefficient > 0 && exponent > 0);
    return length == 0 ? 0 : detail::exponential(std::log(coefficient)+exponent*std::log(length));
}
/// Inverse of length_weight with matching units. See specs/life_history.md.
inline double weight_length(double weight, double coefficient, double exponent) {
    detail::finite({weight,coefficient,exponent});
    detail::require(weight >= 0 && coefficient > 0 && exponent > 0);
    return weight == 0 ? 0 : detail::exponential((std::log(weight)-std::log(coefficient))/exponent);
}
/// Egg count = coefficient * size^exponent; size units are explicit. See specs/life_history.md.
inline double allometric_fecundity(double size, double coefficient, double exponent) {
    return length_weight(size,coefficient,exponent);
}
/// Mature fraction; x can be age or length, slope > 0. See specs/life_history.md.
inline double maturity_logistic(double x, double x50, double slope) {
    detail::finite({x,x50,slope});
    detail::require(slope > 0);
    return detail::sigmoid(detail::scaled_difference(x,x50,slope));
}
/// Mature fractions 0.5 at x50 and 0.95 at x95 > x50. See specs/life_history.md.
inline double maturity_logistic95(double x, double x50, double x95) {
    detail::finite({x,x50,x95});
    detail::require(x95 > x50);
    double span = detail::result(x95-x50);
    return detail::sigmoid(std::log(19.0)*detail::standardize(x,x50,span));
}
/// Mature fraction equals one at and above threshold, zero below. See specs/life_history.md.
inline double maturity_knife_edge(double x, double threshold) {
    detail::finite({x,threshold});
    return x >= threshold ? 1 : 0;
}
/// Then et al. longevity estimator; tmax in years, output per year. See specs/life_history.md.
inline double mortality_then_tmax(double tmax) {
    detail::finite({tmax}); detail::require(tmax > 0);
    return detail::exponential(std::log(4.899)-0.916*std::log(tmax));
}
/// Then et al. growth estimator; k/year, Linf in cm, output per year. See specs/life_history.md.
inline double mortality_then_growth(double k, double linf_cm) {
    detail::finite({k,linf_cm}); detail::require(k > 0 && linf_cm > 0);
    return detail::exponential(std::log(4.118)+0.73*std::log(k)-0.33*std::log(linf_cm));
}
/// Exp(-mortality * dt); both arguments nonnegative. See specs/life_history.md.
inline double survival(double mortality, double dt) {
    detail::finite({mortality,dt}); detail::require(mortality >= 0 && dt >= 0);
    return std::exp(-mortality*dt);
}
/// Instantaneous mortality; 0 < probability <= 1 and dt > 0. See specs/life_history.md.
inline double mortality_from_survival(double probability, double dt) {
    detail::finite({probability,dt}); detail::require(probability > 0 && probability <= 1 && dt > 0);
    return detail::result(-std::log(probability)/dt);
}
/// Time until a specified surviving fraction, not an empirical maximum age. See specs/life_history.md.
inline double longevity_from_mortality(double mortality, double remaining) {
    detail::finite({mortality,remaining}); detail::require(mortality > 0 && remaining > 0 && remaining < 1);
    return detail::result(-std::log(remaining)/mortality);
}
/// Untruncated normal probability in (lower, upper]; bounds may be infinite. See specs/life_history.md.
inline double normal_length_probability(double lower, double upper, double mean, double sd) {
    detail::finite({mean,sd}); detail::bounds(lower,upper); detail::require(mean >= 0 && sd > 0);
    return detail::normal_interval(detail::standardize(lower,mean,sd),detail::standardize(upper,mean,sd));
}
/// Lognormal bin probability, parameterized by arithmetic mean and CV. See specs/life_history.md.
inline double lognormal_length_probability(double lower, double upper, double mean, double cv) {
    detail::finite({mean,cv}); detail::bounds(lower,upper); detail::require(lower >= 0 && mean > 0 && cv > 0);
    double variance = cv <= 1 ? std::log1p(cv*cv) : 2*std::log(cv)+std::log1p((1/cv)*(1/cv));
    double sdlog = std::sqrt(variance); detail::require(sdlog > 0);
    double mu = std::log(mean)-variance/2;
    double lo = lower == 0 ? -std::numeric_limits<double>::infinity() : (std::log(lower)-mu)/sdlog;
    return detail::normal_interval(lo,(std::log(upper)-mu)/sdlog);
}
/// Rows=ages, columns=bins. Spreads are SDs (normal) or CVs (lognormal). See specs/life_history.md.
inline std::vector<std::vector<double>> age_length_key(
    const std::vector<double>& means, const std::vector<double>& spreads,
    const std::vector<double>& edges, const std::string& distribution = "normal") {
    detail::require(!means.empty() && means.size() == spreads.size() && edges.size() >= 2);
    detail::require(distribution == "normal" || distribution == "lognormal");
    std::vector<std::vector<double>> result;
    for (std::size_t i = 0; i < means.size(); ++i) {
        std::vector<double> row;
        for (std::size_t j = 1; j < edges.size(); ++j)
            row.push_back(distribution == "normal" ?
                normal_length_probability(edges[j-1],edges[j],means[i],spreads[i]) :
                lognormal_length_probability(edges[j-1],edges[j],means[i],spreads[i]));
        result.push_back(row);
    }
    return result;
}
}
#endif
