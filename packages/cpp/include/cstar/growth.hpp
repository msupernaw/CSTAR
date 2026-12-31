#ifndef CSTAR_GROWTH_HPP
#define CSTAR_GROWTH_HPP
#include <cmath>
#include <stdexcept>

namespace cstar::growth {
inline double von_bertalanffy(double linf, double k, double t0, double age) {
    if (!std::isfinite(linf) || !std::isfinite(k) || !std::isfinite(t0) ||
        !std::isfinite(age) || linf <= 0 || k < 0 || age < t0) {
        throw std::invalid_argument("Expected finite inputs, linf > 0, k >= 0 and age >= t0");
    }
    if (k == 0) return 0;
    double difference = age-t0;
    double elapsed = std::isfinite(difference) ? k*difference : k*age-k*t0;
    return linf * -std::expm1(-elapsed);
}
}
#endif
