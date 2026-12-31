#ifndef CSTAR_RECRUITMENT_HPP
#define CSTAR_RECRUITMENT_HPP
#include <cmath>
#include <initializer_list>
#include <limits>
#include <stdexcept>

namespace cstar::recruitment {
namespace detail {
inline void check(bool condition) {
    if (!condition) throw std::invalid_argument("Input or result outside the recruitment model domain");
}
inline void inputs(std::initializer_list<double> args) {
    for (double x : args) check(std::isfinite(x));
}
inline double exponential(double x) { double value = std::exp(x); check(std::isfinite(value)); return value; }
inline double softplus(double x) { return (x > 0 ? x : 0) + std::log1p(std::exp(-std::abs(x))); }
inline double logadd(double x, double y) {
    return (x > y ? x : y) + std::log1p(std::exp(-std::abs(x-y)));
}
inline double s0(double r0, double phi0) {
    check(r0 > 0 && phi0 > 0);
    double value = r0*phi0; check(std::isfinite(value) && value > 0); return value;
}
}

/// Stock-independent recruitment; r0 may be zero. See specs/recruitment.md.
inline double constant_recruitment(double r0) {
    detail::inputs({r0}); detail::check(r0 >= 0); return r0;
}
/// alpha*S/(beta+S); alpha is maximum recruitment, beta is S50.
inline double beverton_holt(double alpha, double beta, double spawning) {
    detail::inputs({alpha,beta,spawning}); detail::check(alpha > 0 && beta > 0 && spawning >= 0);
    if (spawning == 0) return 0;
    return detail::exponential(std::log(alpha)-detail::softplus(std::log(beta)-std::log(spawning)));
}
/// Equilibrium/steepness form; 0.2 <= h < 1, S0=r0*phi0.
inline double beverton_holt_steepness(double r0, double phi0, double h, double spawning) {
    detail::inputs({r0,phi0,h,spawning}); double s0 = detail::s0(r0,phi0);
    detail::check(h >= 0.2 && h < 1 && spawning >= 0);
    if (spawning == 0) return 0;
    if (h == 0.2) return detail::exponential(std::log(spawning)-std::log(phi0));
    double denominator = detail::logadd(std::log1p(-h)+std::log(s0),std::log(5*(h-0.2))+std::log(spawning));
    return detail::exponential(std::log(r0)+std::log(4*h)+std::log(spawning)-denominator);
}
/// alpha*S*exp(-beta*S); alpha is low-stock productivity.
inline double ricker(double alpha, double beta, double spawning) {
    detail::inputs({alpha,beta,spawning}); detail::check(alpha > 0 && beta >= 0 && spawning >= 0);
    if (spawning == 0) return 0;
    return detail::exponential(std::log(alpha)+std::log(spawning)-beta*spawning);
}
/// (S/phi0)*exp(A*(1-S/S0)); productivity is nonnegative dimensionless A.
inline double ricker_equilibrium(double r0, double phi0, double productivity, double spawning) {
    detail::inputs({r0,phi0,productivity,spawning}); double s0 = detail::s0(r0,phi0);
    detail::check(productivity >= 0 && spawning >= 0);
    if (spawning == 0) return 0;
    double adjustment = 0;
    if (productivity != 0) {
        double depletion_difference = (spawning-s0)/s0;
        if (std::isfinite(depletion_difference)) adjustment = -productivity*depletion_difference;
        else {
            double log_density = std::log(productivity)+std::log(spawning)-std::log(s0);
            double density = log_density <= 709 ? std::exp(log_density) : std::numeric_limits<double>::infinity();
            adjustment = productivity-density;
        }
    }
    return detail::exponential(std::log(spawning)-std::log(phi0)+adjustment);
}
/// Ricker with A=log(5*h)/0.8; h >= 0.2, including h > 1.
inline double ricker_steepness(double r0, double phi0, double h, double spawning) {
    detail::inputs({r0,phi0,h,spawning}); detail::check(h >= 0.2);
    double log_ratio = h < 1 ? std::log1p((h-0.2)/0.2) : std::log(h)+std::log(5.0);
    return ricker_equilibrium(r0,phi0,log_ratio/0.8,spawning);
}
/// alpha*S^c/(beta+S^c); c >= 1, beta has stock^c units.
inline double beverton_holt_dep(double alpha, double beta, double exponent, double spawning) {
    detail::inputs({alpha,beta,exponent,spawning});
    detail::check(alpha > 0 && beta > 0 && exponent >= 1 && spawning >= 0);
    if (spawning == 0) return 0;
    return detail::exponential(std::log(alpha)-detail::softplus(std::log(beta)-exponent*std::log(spawning)));
}
/// alpha*S/(1+(S/beta)^c); alpha, beta, c > 0.
inline double shepherd(double alpha, double beta, double exponent, double spawning) {
    detail::inputs({alpha,beta,exponent,spawning});
    detail::check(alpha > 0 && beta > 0 && exponent > 0 && spawning >= 0);
    if (spawning == 0) return 0;
    double penalty = detail::softplus(exponent*(std::log(spawning)-std::log(beta)));
    return detail::exponential(std::log(alpha)+std::log(spawning)-penalty);
}
/// Deriso–Schnute with c=0 Ricker limit; for c>0 require beta*c*S <= 1.
inline double deriso(double alpha, double beta, double shape, double spawning) {
    detail::inputs({alpha,beta,shape,spawning}); detail::check(alpha > 0 && beta >= 0 && spawning >= 0);
    if (shape == 0) return ricker(alpha,beta,spawning);
    if (spawning == 0) return 0;
    if (beta == 0) return detail::exponential(std::log(alpha)+std::log(spawning));
    double density = beta*spawning;
    double log_u = std::log(std::abs(shape))+std::log(beta)+std::log(spawning);
    double adjustment;
    if (log_u < -18) {
        double t = std::copysign(std::exp(log_u),shape);
        adjustment = -density*(1+t/2+t*t/3);
    } else if (shape > 0) {
        double t = shape*density;
        if (!(std::isfinite(t) && t > 0)) t = log_u <= 709 ? std::exp(log_u) : std::numeric_limits<double>::infinity();
        detail::check(t <= 1);
        if (t == 1) return 0;
        adjustment = std::log1p(-t)/shape;
    } else adjustment = -detail::softplus(log_u)/std::abs(shape);
    return detail::exponential(std::log(alpha)+std::log(spawning)+adjustment);
}
}
#endif
