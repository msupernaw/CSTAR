#ifndef CSTAR_OVERDISPERSION_HPP
#define CSTAR_OVERDISPERSION_HPP
#include <cstar/observations.hpp>
namespace cstar::overdispersion {
using Vector=observations::Vector;
namespace detail {
inline double concentration(double theta){observations::detail::finite({theta});observations::detail::check(theta>0);return theta;}
inline double inflation(double n,double theta){return 1+(n-1)/(1+theta);}
inline double softplus(double x){return std::max(x,0.0)+std::log1p(std::exp(-std::abs(x)));}
inline double rising_correction(double logalpha,double count){
    Vector terms;terms.reserve(static_cast<std::size_t>(count));
    for(int j=1;j<count;++j)terms.push_back(softplus(std::log(j)-logalpha));
    return observations::detail::sum(terms);
}
inline double factorial_ratio(double logalpha,double count){
    if(count==0)return 0;
    double alpha=std::exp(logalpha);Vector terms={logalpha};
    for(int j=1;j<count;++j)terms.push_back(std::log1p((alpha-1)/(j+1)));
    return observations::detail::sum(terms);
}
}
/// Variance-matched multinomial sample size; zero sample returns zero.
inline double dirichlet_multinomial_effective_sample_size(double sample_size,double concentration){
    auto c=observations::detail::counts({sample_size});double theta=detail::concentration(concentration);
    return c.n==0 ? 0 : c.n/detail::inflation(c.n,theta);
}
/// Full Dirichlet–multinomial NLL; concentration is total theta, sample total <=1,000,000.
inline double dirichlet_multinomial_nll(const Vector& counts,const Vector& probabilities,double concentration){
    auto c=observations::detail::counts(counts);auto p=observations::detail::probabilities(probabilities);double theta=detail::concentration(concentration);
    observations::detail::check(counts.size()==probabilities.size() && c.n<=1000000);
    if(c.n==0)return 0;
    std::size_t support=0;
    for(std::size_t i=0;i<counts.size();++i){if(counts[i]>0 && p.raw[i]==0)return std::numeric_limits<double>::infinity();if(p.raw[i]>0)++support;}
    if(support==1)return 0;
    std::vector<std::size_t> occupied;
    for(std::size_t i=0;i<counts.size();++i)if(counts[i]>0)occupied.push_back(i);
    if(occupied.size()==1){
        auto i=occupied[0];Vector other;
        for(std::size_t j=0;j<counts.size();++j)if(j!=i)other.push_back(p.raw[j]);
        double missing=observations::detail::sum(other)/(1+p.delta),alpha=theta*p.normalized[i];
        Vector terms={-std::log(p.raw[i])+std::log1p(p.delta)};
        for(int j=1;j<c.n;++j)terms.push_back(std::log1p((theta*missing)/(alpha+j)));
        return std::max(0.0,observations::detail::sum(terms));
    }
    double lt=std::log(theta),ld=std::log1p(p.delta);Vector terms;
    if(theta>=c.n){
        terms={observations::multinomial_nll(counts,p.raw),detail::rising_correction(lt,c.n)};
        for(std::size_t i=0;i<counts.size();++i)if(counts[i]>0)terms.push_back(-detail::rising_correction(lt+std::log(p.raw[i])-ld,counts[i]));
    }else{
        terms={detail::factorial_ratio(lt,c.n)};
        for(std::size_t i=0;i<counts.size();++i)if(counts[i]>0)terms.push_back(-detail::factorial_ratio(lt+std::log(p.raw[i])-ld,counts[i]));
    }
    return std::max(0.0,observations::detail::sum(terms));
}
struct DirichletMultinomialResiduals {
    double sample_size,concentration,variance_inflation,effective_sample_size;
    Vector probabilities,observed_proportions,expected_counts,count_variances,raw_residuals,standardized_residuals;
};
/// Marginal count residuals standardized by the inflated binomial variance.
inline DirichletMultinomialResiduals dirichlet_multinomial_residuals(const Vector& counts,const Vector& probabilities,double concentration){
    auto c=observations::detail::counts(counts);auto p=observations::detail::probabilities(probabilities);double theta=detail::concentration(concentration);
    observations::detail::check(counts.size()==probabilities.size() && c.n>0);
    double inflation=detail::inflation(c.n,theta);
    DirichletMultinomialResiduals r;r.sample_size=c.n;r.concentration=theta;r.variance_inflation=inflation;r.effective_sample_size=c.n/inflation;r.probabilities=p.normalized;
    for(std::size_t i=0;i<counts.size();++i){
        double e=c.n*p.normalized[i],d=counts[i]-e,v=(e*(1-p.normalized[i]))*inflation;
        r.observed_proportions.push_back(counts[i]/c.n);r.expected_counts.push_back(e);r.count_variances.push_back(v);r.raw_residuals.push_back(d);r.standardized_residuals.push_back(observations::detail::scaled_residual(d,v));
    }
    return r;
}
}
#endif
