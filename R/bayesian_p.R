#' A function to calculate probability of sign difference relative to the median. This is sometimes called a Bayesian p value (in scare quotes).
#'
#' @param x A vector of MCMC samples.
#' @return bayesian_p(x)
#' @export

bayesian_p = function(x){
 M_x = median(x)
 N_x = length(x)

 if(M_x<0){
   P_x = length(which(x>0))
  } else{
   P_x = length(which(x<0))
  }

 return(P_x/N_x)
}
