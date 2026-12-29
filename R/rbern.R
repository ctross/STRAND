#' A function to simulate Bernoulli data
#'
#' See Rethinking package by R. McElreath for details.
#'
#' @param n Number of samples
#' @param prob Probability
#' @return Binary samples
#' @export

rbern = function(n, prob = 0.5){
   y = rbinom(n, size = 1, prob = prob)
   return(y)
}
