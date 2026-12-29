#' A function to map data for a clustering unit SRM with NumPyro.
#'
#' This is a simple helper function.
#'
#' @param E Individual index array.
#' @param CU Cluster ID of individuals.
#' @return A matrix of cluster unit data mapped to array form.
#' @export
#'

cu_edgelist_from_dyadic_edgelist = function(E, CU){
  Y = matrix(NA, nrow=nrow(E), ncol=2)
  for(s in 1:nrow(E)){
    for(t in 1:2){
      Y[s,t] = CU[E[s,t]]
    }
  }
  return(Y)
}

