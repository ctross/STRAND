#' A function to map data for clustering-unit SRM with NumPyro.
#'
#' This is a simple helper function.
#'
#' @param base_data Data on within cluster predictors.
#' @param within_filter A matrix to filter out between-cluster data.
#' @return An of cluster unit data mapped to dyads.
#' @export
#'

within_set_to_long = function(base_data, within_filter){
  for(s in 1:dim(base_data)[3]){
    base_data[,,s] = base_data[,,s] * within_filter
  }
    return(base_data)
}

