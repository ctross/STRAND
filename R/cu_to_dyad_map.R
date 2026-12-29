#' A function to map data for a clustering unit SRM with NumPyro.
#'
#' This is a simple helper function.
#'
#' @param N_id N individuals.
#' @param CU Cluster ID of individuals.
#' @param pred_set A predictor set.
#' @return A matrix of cluster unit data mapped to dyads.
#' @export
#'

cu_to_dyad_map = function(N_id, CU, pred_set){
  Y = array(NA, c(N_id, N_id, dim(pred_set)[3]))

    for(i in 1:N_id){
     for(j in 1:N_id){
      for(q in 1:dim(pred_set)[3]){
         if(CU[i] != CU[j]){
           Y[i,j,q] = pred_set[CU[i], CU[j], q]
         } else{
           Y[i,j,q] = 0
         }
        }
      }
    }

  return(Y)
}

