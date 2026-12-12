#' A function to summarize samples
#'
#' This is a simple helper function to summarize samples. 
#'
#' @param y A string.
#' @param x Samples.
#' @param z HPDI level
#' @param extras Add ess and rhat
#' @return A vector of summaries.
#' @export
#'

sum_stats = function(y, x, z, extras=TRUE){
      bob = rep(NA, 10)
      dig = 3
      bob[1] = y
      bob[2] = round(median(x),dig)
      bob[3] = round(HPDI(x, z)[1],dig)
      bob[4] = round(HPDI(x, z)[2],dig)
      bob[5] = round(mean(x),dig)
      bob[6] = round(sd(x),dig)
      bob[7] = round(bayesian_p(x),dig)
      bob[8] = round(posterior::rhat(x), dig)
      bob[9] = round(posterior::ess_bulk(x), 1)
      bob[10] = round(posterior::ess_tail(x), 1)

      return(bob)
      }
