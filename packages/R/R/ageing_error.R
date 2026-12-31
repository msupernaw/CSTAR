# True-age rows, observed-bin columns; specs/ageing_error.md.
validate_ageing_error <- function(error_matrix) {
  matrix <- .pop_matrix(error_matrix);.obs_check(nrow(matrix)>0)
  for(i in seq_len(nrow(matrix))) matrix[i,] <- .obs_probabilities(matrix[i,])$normalized
  matrix
}
ageing_error_normal <- function(means,sds,edges) {
  .obs_check(is.numeric(means) && !is.complex(means) && is.null(dim(means)) && length(means)>0 && all(is.finite(means)))
  sds <- .pop_vector(sds);.obs_check(length(means)==length(sds))
  .obs_check(is.numeric(edges) && !is.complex(edges) && is.null(dim(edges)) && length(edges)>=2 && !anyNA(edges))
  .obs_check(edges[1L]==-Inf && edges[length(edges)]==Inf && all(is.finite(edges[-c(1L,length(edges))])) && all(diff(edges)>0))
  matrix <- matrix(0,nrow=length(means),ncol=length(edges)-1L)
  for(i in seq_along(means)) for(j in seq_len(ncol(matrix))) {
    matrix[i,j] <- if(sds[i]==0) as.double(edges[j]<=means[i] && means[i]<edges[j+1L]) else
      .cstar_normal_interval(.cstar_standardize(edges[j],means[i],sds[i]),.cstar_standardize(edges[j+1L],means[i],sds[i]))
  }
  validate_ageing_error(matrix)
}
apply_ageing_error <- function(values,error_matrix) {
  values <- .pop_vector(values);matrix <- validate_ageing_error(error_matrix);.obs_check(length(values)==nrow(matrix))
  vapply(seq_len(ncol(matrix)),function(j) {
    keep <- values>0 & matrix[,j]>0
    .pop_logsum(log(values[keep])+log(matrix[keep,j]))
  },numeric(1))
}
observed_age_composition <- function(values,error_matrix) {
  age_composition(apply_ageing_error(age_composition(values),error_matrix))
}
compose_ageing_error <- function(first,second) {
  first <- validate_ageing_error(first);second <- validate_ageing_error(second);.obs_check(ncol(first)==nrow(second))
  result <- matrix(0,nrow=nrow(first),ncol=ncol(second))
  for(i in seq_len(nrow(first))) for(j in seq_len(ncol(second))) result[i,j] <- min(1,.obs_sum(first[i,]*second[,j]))
  validate_ageing_error(result)
}
