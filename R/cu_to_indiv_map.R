#' A function to map data for clustering unit SRM with numpyro
#'
#' This is a simple helper function.
#'
#' @param N_id N individuals.
#' @param CU Cluster of individuals.
#' @param pred_set A predictor set.
#' @return A matrix of cluster unit data mapped to individuals.
#' @export
#'

cu_to_indiv_map = function(N_id, CU, pred_set){
    Y = matrix(NA, N_id, ncol(pred_set))

    for(i in 1:N_id){
      for(q in 1:ncol(pred_set)){
        Y[i,q] = pred_set[CU[i],q]
      }
    }

    return(Y)
  }

