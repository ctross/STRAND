#' A function to take the logit transform of a value.
#'
#' See the Rethinking package from R. McElreath for details.
#'
#' @param x value
#' @return logit(x)
#' @export

logit = function(x){
  y = log(x) - log(1 - x)
  return(y)
}
