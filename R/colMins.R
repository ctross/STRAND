#' A function to compute the min by column
#'
#' Simpler helper function.
#'
#' @param x Input array.
#' @param margin Margin over which to compute the min.
#' @return colMins(x, margin)
#' @export

colMins = function(x, margin=2){
  m = apply(x, MARGIN=c(margin), min, na.rm=TRUE)
  return(m)
 }  
             