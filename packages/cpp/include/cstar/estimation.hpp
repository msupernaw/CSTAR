#ifndef CSTAR_ESTIMATION_HPP
#define CSTAR_ESTIMATION_HPP
#include <cstar/observations.hpp>
#include <set>
namespace cstar::estimation {
using Vector=observations::Vector;
namespace detail {
inline void bounds(double lower,double upper){observations::detail::finite({lower,upper});observations::detail::check(lower<upper);}
inline double logdistance(double upper,double lower){double d=upper-lower;return std::isfinite(d) ? std::log(d) : std::log(upper/2-lower/2)+std::log(2.0);}
}
/// exp(u); strictly positive and finite rounded result required.
inline double positive_transform(double unconstrained){
    observations::detail::finite({unconstrained});double v=std::exp(unconstrained);observations::detail::check(std::isfinite(v)&&v>0);return v;
}
inline double inverse_positive_transform(double value){observations::detail::finite({value});observations::detail::check(value>0);return std::log(value);}
/// Scaled logistic on an open interval; rounded endpoints are errors.
inline double bounded_transform(double unconstrained,double lower,double upper){
    observations::detail::finite({unconstrained});detail::bounds(lower,upper);
    double tail=std::exp(-std::abs(unconstrained));tail/=1+tail;double width=upper-lower,value;
    if(std::isfinite(width))value=unconstrained>=0 ? upper-width*tail : lower+width*tail;
    else value=unconstrained>=0 ? lower*tail+upper*(1-tail) : lower*(1-tail)+upper*tail;
    observations::detail::check(std::isfinite(value)&&lower<value&&value<upper);return value;
}
inline double inverse_bounded_transform(double value,double lower,double upper){
    observations::detail::finite({value});detail::bounds(lower,upper);observations::detail::check(lower<value&&value<upper);
    return detail::logdistance(value,lower)-detail::logdistance(upper,value);
}
inline double positive_log_jacobian(double unconstrained){observations::detail::finite({unconstrained});return unconstrained;}
inline double bounded_log_jacobian(double unconstrained,double lower,double upper){
    observations::detail::finite({unconstrained});detail::bounds(lower,upper);
    return (detail::logdistance(upper,lower)-std::abs(unconstrained))-2*std::log1p(std::exp(-std::abs(unconstrained)));
}
struct Objective {
    std::vector<std::string> names;Vector contributions,weights,weighted_contributions;double total;
};
/// Named objective accounting, retaining supplied constants; no implicit Jacobians or priors.
inline Objective assemble_objective(const std::vector<std::string>& names,const Vector& contributions,const Vector& weights){
    observations::detail::check(!names.empty()&&names.size()==contributions.size()&&names.size()==weights.size());
    std::set<std::string> unique;
    for(const auto& n:names)observations::detail::check(!n.empty()&&unique.insert(n).second);
    population::detail::vector(weights);Objective r;r.names=names;r.contributions=contributions;r.weights=weights;bool infinite=false;double scale=0;
    for(std::size_t i=0;i<names.size();++i){
        double v=contributions[i],w=weights[i];observations::detail::check(!std::isnan(v)&&v!=-std::numeric_limits<double>::infinity());
        double term=w==0 ? 0 : v*w;observations::detail::check(std::isinf(v)||std::isfinite(term));
        r.weighted_contributions.push_back(term);if(std::isinf(term))infinite=true;else scale=std::max(scale,std::abs(term));
    }
    if(infinite)r.total=std::numeric_limits<double>::infinity();
    else if(scale==0)r.total=0;
    else {Vector scaled;for(double v:r.weighted_contributions)scaled.push_back(v/scale);r.total=scale*observations::detail::sum(scaled);observations::detail::check(!std::isnan(r.total)&&r.total!=-std::numeric_limits<double>::infinity());}
    return r;
}
inline Objective assemble_objective(const std::vector<std::string>& names,const Vector& contributions){return assemble_objective(names,contributions,Vector(names.size(),1));}
}
#endif
