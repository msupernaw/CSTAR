#ifndef CSTAR_AGEING_ERROR_HPP
#define CSTAR_AGEING_ERROR_HPP
#include <cstar/observations.hpp>
#include <cstar/life_history.hpp>
namespace cstar::ageing_error {
using Vector=population::Vector;using Matrix=population::Matrix;
/// Fresh row-stochastic matrix: rows=true age, columns=observed bins.
inline Matrix validate_ageing_error(const Matrix& error_matrix){
    population::detail::matrix(error_matrix);observations::detail::check(!error_matrix.empty());Matrix result;
    for(const auto& row:error_matrix)result.push_back(observations::detail::probabilities(row).normalized);
    return result;
}
/// Normal reading errors; full infinite tails, zero SD uses [lower,upper) bins.
inline Matrix ageing_error_normal(const Vector& means,const Vector& sds,const Vector& edges){
    observations::detail::check(!means.empty() && means.size()==sds.size() && edges.size()>=2);
    for(double m:means)observations::detail::finite({m});population::detail::vector(sds);
    observations::detail::check(edges.front()==-std::numeric_limits<double>::infinity() && edges.back()==std::numeric_limits<double>::infinity());
    for(std::size_t j=1;j<edges.size();++j)observations::detail::check(edges[j-1]<edges[j]);
    for(std::size_t j=1;j+1<edges.size();++j)observations::detail::check(std::isfinite(edges[j]));
    Matrix result;
    for(std::size_t i=0;i<means.size();++i){
        Vector row;
        for(std::size_t j=1;j<edges.size();++j)row.push_back(sds[i]==0 ? double(edges[j-1]<=means[i] && means[i]<edges[j]) :
            life_history::detail::normal_interval(life_history::detail::standardize(edges[j-1],means[i],sds[i]),life_history::detail::standardize(edges[j],means[i],sds[i])));
        result.push_back(row);
    }
    return validate_ageing_error(result);
}
/// Map expected true-age amounts to observed-bin amounts, retaining units.
inline Vector apply_ageing_error(const Vector& values,const Matrix& error_matrix){
    population::detail::vector(values);auto matrix=validate_ageing_error(error_matrix);observations::detail::check(values.size()==matrix.size());Vector result;
    for(std::size_t j=0;j<matrix[0].size();++j){
        Vector terms;
        for(std::size_t i=0;i<values.size();++i)if(values[i]>0 && matrix[i][j]>0)terms.push_back(std::log(values[i])+std::log(matrix[i][j]));
        result.push_back(population::detail::logsum(terms));
    }
    return result;
}
/// Normalize true-age amounts and map to observed-bin probabilities.
inline Vector observed_age_composition(const Vector& values,const Matrix& error_matrix){
    return observations::age_composition(apply_ageing_error(observations::age_composition(values),error_matrix));
}
/// Compose true->intermediate and intermediate->observed conditional matrices.
inline Matrix compose_ageing_error(const Matrix& first,const Matrix& second){
    auto a=validate_ageing_error(first),b=validate_ageing_error(second);observations::detail::check(a[0].size()==b.size());Matrix result;
    for(const auto& row:a){
        Vector output;
        for(std::size_t j=0;j<b[0].size();++j){Vector terms;for(std::size_t k=0;k<b.size();++k)terms.push_back(row[k]*b[k][j]);output.push_back(std::min(1.0,observations::detail::sum(terms)));}
        result.push_back(output);
    }
    return validate_ageing_error(result);
}
}
#endif
