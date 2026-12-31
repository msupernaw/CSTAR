#ifndef CSTAR_SELECTIVITY_HPP
#define CSTAR_SELECTIVITY_HPP
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

namespace cstar::selectivity {
namespace detail {
inline void check(bool condition) {
    if (!condition) throw std::invalid_argument("Input outside the selectivity domain");
}
inline void finite(std::initializer_list<double> values) {
    for (double x : values) check(std::isfinite(x));
}
inline void vector(const std::vector<double>& values) {
    check(!values.empty());
    for (double x : values) check(std::isfinite(x));
}
inline double scaled_difference(double x, double center, double scale) {
    double difference=x-center;
    return std::isfinite(difference) ? scale*difference : scale*x-scale*center;
}
inline double standardize(double x, double center, double width) {
    double difference=x-center;
    return std::isfinite(difference) ? difference/width : x/width-center/width;
}
inline double sigmoid(double z) {
    if (z >= 0) return 1/(1+std::exp(-z));
    double value=std::exp(z);
    return value/(1+value);
}
}

/// Ascending logistic; positive inverse-coordinate slope. See specs/selectivity.md.
inline double selectivity_logistic(double x, double x50, double slope) {
    detail::finite({x,x50,slope}); detail::check(slope > 0);
    return detail::sigmoid(detail::scaled_difference(x,x50,slope));
}
/// Logistic with selectivity 0.5 at x50 and 0.95 at x95 > x50.
inline double selectivity_logistic95(double x, double x50, double x95) {
    detail::finite({x,x50,x95}); detail::check(x95 > x50);
    double span=x95-x50;
    double ratio=std::isfinite(span) ? detail::standardize(x,x50,span) : (x/2-x50/2)/(x95/2-x50/2);
    return detail::sigmoid(std::log(19.0)*ratio);
}
/// Raw product of logistic limbs, positive slopes, ascending50 <= descending50.
inline double selectivity_double_logistic(double x, double ascending50, double ascending_slope,
                                          double descending50, double descending_slope) {
    detail::finite({x,ascending50,ascending_slope,descending50,descending_slope});
    detail::check(ascending50 <= descending50 && ascending_slope > 0 && descending_slope > 0);
    return detail::sigmoid(detail::scaled_difference(x,ascending50,ascending_slope))*
           detail::sigmoid(detail::scaled_difference(descending50,x,descending_slope));
}
/// Gaussian shape with peak one and positive width sd, not a normalized density.
inline double selectivity_normal(double x, double peak, double sd) {
    detail::finite({x,peak,sd}); detail::check(sd > 0);
    double z=detail::standardize(x,peak,sd);
    return std::exp(-0.5*z*z);
}
/// Two Gaussian limbs sharing a single peak; no plateau or tail-control parameters.
inline double selectivity_double_normal(double x, double peak, double left_sd, double right_sd) {
    detail::finite({x,peak,left_sd,right_sd}); detail::check(left_sd > 0 && right_sd > 0);
    return selectivity_normal(x,peak,x < peak ? left_sd : right_sd);
}
/// Linear interpolation; relative values >= 0. Tail policy: constant (default), zero, error.
inline double selectivity_tabulated(double x, const std::vector<double>& knots,
                                    const std::vector<double>& values, const std::string& extrapolation="constant") {
    detail::finite({x}); detail::vector(knots); detail::vector(values);
    detail::check(knots.size() >= 2 && knots.size() == values.size());
    for (std::size_t i=1;i<knots.size();++i) detail::check(knots[i] > knots[i-1]);
    for (double value : values) detail::check(value >= 0);
    detail::check(extrapolation == "constant" || extrapolation == "zero" || extrapolation == "error");
    if (x < knots.front() || x > knots.back()) {
        detail::check(extrapolation != "error");
        if (extrapolation == "zero") return 0;
        return x < knots.front() ? values.front() : values.back();
    }
    auto i=static_cast<std::size_t>(std::upper_bound(knots.begin(),knots.end(),x)-knots.begin()-1);
    if (x == knots[i]) return values[i];
    double lo=knots[i],hi=knots[i+1],span=hi-lo;
    double fraction=std::isfinite(span) ? (x-lo)/span : (x/2-lo/2)/(hi/2-lo/2);
    double left=values[i],right=values[i+1];
    double result=left <= right ? left+fraction*(right-left) : right+(1-fraction)*(left-right);
    return std::min(std::max(left,right),std::max(std::min(left,right),result));
}
/// Normalize nonnegative samples by their positive sampled maximum; reject empty/all-zero input.
inline std::vector<double> normalize_selectivity(const std::vector<double>& values) {
    detail::vector(values);
    for (double x : values) detail::check(x >= 0);
    double maximum=*std::max_element(values.begin(),values.end()); detail::check(maximum > 0);
    std::vector<double> result; result.reserve(values.size());
    for (double x : values) result.push_back(x/maximum);
    return result;
}
/// Evaluate a scalar callable in supplied grid order; optionally normalize sampled values.
template<typename Evaluator>
std::vector<double> selectivity_on_grid(const std::vector<double>& grid, Evaluator evaluator, bool normalize=false) {
    detail::vector(grid);
    std::vector<double> values; values.reserve(grid.size());
    for (double x : grid) {
        double value=evaluator(x); detail::check(std::isfinite(value) && value >= 0); values.push_back(value);
    }
    return normalize ? normalize_selectivity(values) : values;
}
}
#endif
