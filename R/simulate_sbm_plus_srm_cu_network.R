#' A function to simulate single layer directed networks using a combined stochastic block and social relations model with clustering unit effects
#'
#' This is a function to simulate single layer network data with a stochastic block structure, sender-receiver effects, and dyadic reciprocity. This function
#' is essentially the union of a social relations model and a stochastic block model. Includes SRM structure at both individual and clustering unit level.
#'
#' @param N_id Number of individuals.
#' @param N_cu Number of clustering units.
#' @param CU Clustering units of each individual.
#' @param B List of matrices that hold intercept and offset terms. Log-odds. The first matrix should be  1 x 1 with the value being the intercept term.
#' @param V Number of blocking variables in B.
#' @param groups Dataframe of the block IDs of each individual for each variable in B.
#' @param sr_mu Mean A vector for sender and receivier random effects. In most cases, this should be c(0,0).
#' @param dr_mu Mean A for dyadic random effects. In most cases, this should be 0.
#' @param sr_sigma A standard deviation vector for sender and receivier random effects. The first element controls node-level variation in out-degree, the second in in-degree.
#' @param dr_sigma Standard deviation for dyadic random effects.
#' @param sr_rho Correlation of sender-receiver effects (i.e., generalized reciprocity).
#' @param dr_rho Correlation of dyad effects (i.e., dyadic reciprocity).
#' @param cu_dr_mu Mean for dyadic random effects. In most cases, this should be 0.
#' @param cu_dr_sigma Standard deviation for dyadic random effects.
#' @param cu_dr_rho Correlation of dyad effects (i.e., dyadic reciprocity).
#' @param cu_sr_mu Mean A vector for sender and receivier random effects. In most cases, this should be c(0,0,0).
#' @param cu_sr_sigma A standard deviation vector for sender, receivier, and within cu random effects. The first element controls cu-level variation in out-degree, the second in in-degree, and finally in within cu.
#' @param cu_sr_rho Correlation of sender-receiver-within cu effects (i.e., generalized reciprocity).
#' @param error_sigma Standard deviation for measurement error in Gaussian models.
#' @param outcome_mode Outcome mode: can be "bernoulli", "poisson", "binomial", or "gaussian".
#' @param link_mode Link mode: can be "logit", "probit", "log", or "identity". For poisson, you must use log. For Gaussian you must use identity.
#' @param individual_predictors An N_id by N_individual_parameters matrix of covariates.
#' @param dyadic_predictors An N_id by N_id by N_dyadic_parameters array of covariates.
#' @param individual_effects A 2 by N_individual_parameters matrix of slopes. The first row gives effects of focal characteristics (on out-degree).  The second row gives effects of target characteristics (on in-degree).
#' @param dyadic_effects An N_dyadic_parameters vector of slopes.
#' @param cu_individual_predictors An N_cu by N_cu_individual_parameters matrix of covariates.
#' @param cu_dyadic_predictors An N_cu by N_cu by N_cu_dyadic_parameters array of covariates.
#' @param cu_individual_effects A 3 by N_cu_individual_parameters matrix of slopes. The first row gives effects of focal characteristics (on out-degree). The second row gives effects of target characteristics (on in-degree). And third on within cu.
#' @param cu_dyadic_effects An N_cu_dyadic_parameters vector of slopes.
#' @return A list of objects including: network (an adjacency matrix of binary outcomes), tie_strength (an adjacency matrix with probability weights), 
#' group_ids (a vector of length N_id, giving the group of each individual), individual_predictors (the supplied covariate data is saved along with the network data), 
#' and dyadic_predictors (the supplied covariate data is saved along with the network data).
#' @export

                                                                                             
simulate_sbm_plus_srm_cu_network = function( N_id = 99,                                                                                # Number of respondents
                                             N_cu = 30,                                                                                # Number of households
                                             CU = NULL,                                                                                # Cluster ID of each respondent
                                             B = NULL,                                                                                 # Tie probabilities
                                             V = 3,                                                                                    # Blocking variables
                                             groups=NULL,                                                                              # Group IDs
                                             sr_mu = c(0,0),                                                                           # Average sender (cell 1) and reciever (cell 2) effect log odds
                                             sr_sigma = c(0.3, 1.5),                                                                   # Sender (cell 1) and reciever (cell 2) effect variances 
                                             sr_rho = 0.6,                                                                             # Correlation of sender and reciever effects
                                             dr_mu = 0,                                                                                # 
                                             dr_sigma = 1,                                                                             # Variance of dyad effects 
                                             dr_rho = 0.7,                                                                             # Correlation of i to j dyad effect and j to i dyad effect 
                                             cu_sr_mu = c(0, 0, 0),                                                                    # Average sender (cell 1), reciever (cell 2), and within cu (cell 3) effect log odds
                                             cu_sr_sigma = c(0.3, 1.5, 1.2),                                                           # Sender (cell 1), reciever (cell 2), and within cu effect variances 
                                             cu_sr_rho = structure(c(1, -0.25, 0.25, -0.25, 1, 0.65, 0.25, 0.65, 1), dim = c(3L, 3L)), # Correlation of sender, reciever, and within effects
                                             cu_dr_mu = 0,                                                                             # 
                                             cu_dr_sigma = 1,                                                                          # Variance of dyad effects 
                                             cu_dr_rho = 0.7,                                                                          # Correlation of i to j dyad effect and j to i dyad effect
                                             error_sigma = 0.3,                                                                        # Error variance in Gaussian model
                                             outcome_mode="bernoulli",                                                                 # outcome mode
                                             link_mode = "logit",                                                                      # link mode
                                             individual_predictors = NULL,                                                             # A matrix of covariates
                                             dyadic_predictors = NULL,                                                                 # An array of covariates
                                             individual_effects = NULL,                                                                # Effects of predictors on sender (row 1), receiver (row 2), and within cu (row3)
                                             dyadic_effects = NULL,                                                                    # The effects of predictors on dyadic ties
                                             cu_individual_predictors = NULL,                                                          # A matrix of covariates
                                             cu_dyadic_predictors = NULL,                                                              # An array of covariates
                                             cu_individual_effects = NULL,                                                             # Effects of predictors on sender (row 1), receiver (row 2), and within cu (row3)
                                             cu_dyadic_effects = NULL                                                                  # The effects of predictors on dyadic ties
                                         )
{
   ##################################### Run some checks
   ######### Individual parameters
   if(!is.null(individual_predictors)){
   if(is.null(individual_effects)){
    stop("If individual_predictors is supplied, a matching matrix of individual_effects must be supplied.")
   }

   if(length(individual_effects[1,]) != length(individual_predictors[1,])){
    stop("The number of columns of individual_effects must match that of individual_predictors.")
   }

   if(nrow(individual_effects) != 2 ){
    stop("The number of rows of individual_effects must be 2: one for sender effects, the other for receiver. Un-needed slopes can be set to 0.")
   }

   if(nrow(individual_predictors) != N_id ){
    stop("The number of rows of individual_predictors must be N_id.")
   }
   }

   ######### Household parameters
   if(!is.null(cu_individual_predictors)){
   if(is.null(cu_individual_effects)){
    stop("If cu_individual_predictors is supplied, a matching matrix of cu_individual_effects must be supplied.")
   }

   if(length(cu_individual_effects[1,]) != length(cu_individual_predictors[1,])){
    stop("The number of columns of cu_individual_effects must match that of cu_individual_predictors.")
   }

   if(nrow(cu_individual_effects) != 3 ){
    stop("The number of rows of cu_individual_effects must be 3: one for sender effects, one for receiver effects, and one for within cu effects. Un-needed slopes can be set to 0.")
   }

   if(nrow(cu_individual_predictors) != N_cu ){
    stop("The number of rows of cu_individual_predictors must be N_cu.")
   }
   }

# Create ind-level correlation matrices 
Rho_sr = Rho_dr = diag(c(1,1))
Rho_sr[1,2] = Rho_sr[2,1] = sr_rho
Rho_dr[1,2] = Rho_dr[2,1] = dr_rho

# Create cu-level correlation matrices 
cu_Rho_dr = diag(c(1,1))
cu_Rho_dr[1,2] = cu_Rho_dr[2,1] = cu_dr_rho
cu_Rho_sr = cu_sr_rho

# Varying effects on individuals
sr_pure = sr = matrix(NA, nrow=N_id, ncol=2)
for( i in 1:N_id){
 sr_pure[i,] = sr[i,] = rmvnorm2(1 , Mu=sr_mu, sigma=sr_sigma, Rho=Rho_sr ) 

 if(!is.null(individual_predictors)){
  sr[i,1] = sr[i,1] + sum(individual_effects[1,]*individual_predictors[i,]) 
  sr[i,2] = sr[i,2] + sum(individual_effects[2,]*individual_predictors[i,]) 
  }
 }

# Varying effects on households
 cu_sr_pure = cu_sr = matrix(NA, nrow=N_cu, ncol=3)
for( i in 1:N_cu){
 cu_sr_pure[i,] = cu_sr[i,] = rmvnorm2(1 , Mu=cu_sr_mu, sigma=cu_sr_sigma, Rho=cu_Rho_sr ) 

 if(!is.null(cu_individual_predictors)){
  cu_sr[i,1] = cu_sr[i,1] + sum(cu_individual_effects[1,]*cu_individual_predictors[i,]) 
  cu_sr[i,2] = cu_sr[i,2] + sum(cu_individual_effects[2,]*cu_individual_predictors[i,]) 
  cu_sr[i,3] = cu_sr[i,3] + sum(cu_individual_effects[3,]*cu_individual_predictors[i,]) 
  }
 }

 # cu dyadic effects. Loop over upper triangle and create ties from i to j, and j to i
 cu_dr_pure = cu_dr = matrix(NA, nrow=N_cu, ncol=N_cu)
 for( i in 1:(N_cu-1) ){
  for( j in (i+1):N_cu){
   cu_dr_scrap = rmvnorm2(1, Mu=rep(cu_dr_mu,2), sigma=rep(cu_dr_sigma,2), Rho=cu_Rho_dr)

    cu_dr_pure[i,j] = cu_dr_scrap[1] 
    cu_dr_pure[j,i] = cu_dr_scrap[2] 

   if(!is.null(cu_dyadic_predictors)){
    cu_dr_scrap[1] = cu_dr_scrap[1] + sum(cu_dyadic_effects*cu_dyadic_predictors[i,j,]) 
    cu_dr_scrap[2] = cu_dr_scrap[2] + sum(cu_dyadic_effects*cu_dyadic_predictors[j,i,]) 
    }

    cu_dr[i,j] = cu_dr_scrap[1] 
    cu_dr[j,i] = cu_dr_scrap[2] 
 }}

 for(i in 1:N_cu){
  cu_dr_pure[i,i] = cu_sr_pure[i,3]
  cu_dr[i,i] = cu_sr[i,3] 
 }

# Build true network
dr_pure = dr = p = y_true = matrix(NA, N_id, N_id)
samps = matrix(rpois(N_id^2, 15), nrow=N_id, ncol=N_id)

# Loop over upper triangle and create ties from i to j, and j to i
for ( i in 1:(N_id-1) ){
    for ( j in (i+1):N_id){
# Dyadic effects
 dr_scrap = rmvnorm2(1, Mu=rep(dr_mu,2), sigma=rep(dr_sigma,2), Rho=Rho_dr)

 if(!is.null(dyadic_predictors)){
  dr_scrap[1] = dr_scrap[1] + sum(dyadic_effects*dyadic_predictors[i,j,]) 
  dr_scrap[2] = dr_scrap[2] + sum(dyadic_effects*dyadic_predictors[j,i,]) 
  }

 B_i_j = B_j_i = c()
  for(v in 1:V){
    B_i_j[v] =  B[[v]][groups[i,v] , groups[j,v] ]
    B_j_i[v] =  B[[v]][groups[j,v] , groups[i,v] ]
  }

 dr_pure[i,j] = dr_scrap[1] 
 dr_pure[j,i] = dr_scrap[2] 

 dr[i,j] = dr_scrap[1] + sum(B_i_j)
 dr[j,i] = dr_scrap[2] + sum(B_j_i)

# Simulate outcomes
if(outcome_mode=="bernoulli"){
 if(link_mode=="logit"){
 p[i,j] = inv_logit( sr[i,1] + sr[j,2] + dr[i,j] + cu_sr[CU[i],1] + cu_sr[CU[j],2] + cu_dr[CU[i],CU[j]])
 y_true[i,j] = rbern( 1 , p[i,j] )

 p[j,i] = inv_logit( sr[j,1] + sr[i,2] + dr[j,i] + cu_sr[CU[j],1] + cu_sr[CU[i],2] + cu_dr[CU[j],CU[i]])
 y_true[j,i] = rbern( 1 , p[j,i] )
 }

 if(link_mode=="probit"){
 p[i,j] = pnorm( sr[i,1] + sr[j,2] + dr[i,j] + cu_sr[CU[i],1] + cu_sr[CU[j],2] + cu_dr[CU[i],CU[j]])
 y_true[i,j] = rbern( 1 , p[i,j] )

 p[j,i] = pnorm( sr[j,1] + sr[i,2] + dr[j,i] + cu_sr[CU[j],1] + cu_sr[CU[i],2] + cu_dr[CU[j],CU[i]])
 y_true[j,i] = rbern( 1 , p[j,i] )
 }
 }

if(outcome_mode=="binomial"){
  if(link_mode=="logit"){
 p[i,j] = inv_logit( sr[i,1] + sr[j,2] + dr[i,j] + cu_sr[CU[i],1] + cu_sr[CU[j],2] + cu_dr[CU[i],CU[j]])
 y_true[i,j] = rbinom( 1 , size=samps[i,j], prob=p[i,j] )

 p[j,i] = inv_logit( sr[j,1] + sr[i,2] + dr[j,i] + cu_sr[CU[j],1] + cu_sr[CU[i],2] + cu_dr[CU[j],CU[i]])
 y_true[j,i] = rbinom( 1 , size=samps[j,i], prob=p[j,i] )
 }

 if(link_mode=="probit"){
 p[i,j] = pnorm( sr[i,1] + sr[j,2] + dr[i,j] + cu_sr[CU[i],1] + cu_sr[CU[j],2] + cu_dr[CU[i],CU[j]])
 y_true[i,j] = rbinom( 1 , size=samps[i,j], prob=p[i,j] )

 p[j,i] = pnorm( sr[j,1] + sr[i,2] + dr[j,i] + cu_sr[CU[j],1] + cu_sr[CU[i],2] + cu_dr[CU[j],CU[i]])
 y_true[j,i] = rbinom( 1 , size=samps[j,i], prob=p[j,i] )
 }
 }

 if(outcome_mode=="poisson"){
  if(link_mode=="log"){
 p[i,j] = exp( sr[i,1] + sr[j,2] + dr[i,j] + cu_sr[CU[i],1] + cu_sr[CU[j],2] + cu_dr[CU[i],CU[j]])
 y_true[i,j] = rpois( 1 , p[i,j] )

 p[j,i] = exp( sr[j,1] + sr[i,2] + dr[j,i] + cu_sr[CU[j],1] + cu_sr[CU[i],2] + cu_dr[CU[j],CU[i]])
 y_true[j,i] = rpois( 1 , p[j,i] )
 }
 }

 if(outcome_mode=="gaussian"){
  if(link_mode=="identity"){
 p[i,j] = ( sr[i,1] + sr[j,2] + dr[i,j] + cu_sr[CU[i],1] + cu_sr[CU[j],2] + cu_dr[CU[i],CU[j]])
 y_true[i,j] = rnorm( 1 , p[i,j], error_sigma )

 p[j,i] = ( sr[j,1] + sr[i,2] + dr[j,i] + cu_sr[CU[j],1] + cu_sr[CU[i],2] + cu_dr[CU[j],CU[i]])
 y_true[j,i] = rnorm( 1 , p[i,j], error_sigma )
 }
 }

  }
    }

for ( i in 1:N_id ){
    y_true[i,i] = 0
    p[i,i] = 0
    dr[i,i] = 0
 }

return(list(network=y_true, tie_strength=p,  group_ids=groups, individual_predictors=individual_predictors, dyadic_predictors=dyadic_predictors, cu_ids=CU,
            cu_individual_predictors=cu_individual_predictors, cu_dyadic_predictors=cu_dyadic_predictors, sr=sr, dr=dr, cu_sr=cu_sr, cu_dr=cu_dr, samps=samps,
            sr_pure=sr_pure, dr_pure=dr_pure, cu_sr_pure=cu_sr_pure, cu_dr_pure=cu_dr_pure
            ))
}










 