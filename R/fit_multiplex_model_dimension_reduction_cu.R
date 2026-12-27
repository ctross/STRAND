#' A function to run combined stochastic block and social relations models with clustering-unit effects using the STRAND framework 
#' 
#' This function allows users to analyze empirical or simulated data using a Bayesian stochastic block and social relations model in Stan. The user must supply a STRAND data object,
#' and a series of formulas following standard lm() style syntax. 
#'
#' It is important to note that all individuals block (or group) assignment must be supplied as data.  Latent groups will be supported in future releases of STRAND.
#'
#' @param data A data object of class STRAND, prepared using the make_strand_data() function. The data object must include all covariates used in the formulas listed below.
#' @param block_regression A formula for the block-level predictors. This should be specified as in lm(), e.g.: ~ Ethnicity + Sex. Dont use interactions, however.
#' @param focal_regression A formula for the predictors of out-degree (i.e., focal effects, or the effects of individual covariates on outgoing ties). This should be specified as in lm(), e.g.: ~ Age * Education
#' @param target_regression A formula for the predictors of in-degree (i.e., target effects, or the effects of individual covariates on incoming ties). This should be specified as in lm(), e.g.: ~ Age * Education
#' @param dyad_regression A formula for the predictors of dyadic relationships. This should be specified as in lm(), e.g.: ~ Kinship + Friendship
#' @param cu_focal_regression A formula for the clustering-unit predictors of out-degree (i.e., focal effects, or the effects of individual covariates on outgoing ties). This should be specified as in lm(), e.g.: ~ Wealth 
#' @param cu_target_regression A formula for the clustering-unit predictors of in-degree (i.e., target effects, or the effects of individual covariates on incoming ties). This should be specified as in lm(), e.g.: ~ Wealth * Residents
#' @param cu_within_regression A formula for the clustering-unit predictors of within clustering-unit relationships. This should be specified as in lm(), e.g.: ~ Wealth
#' @param cu_between_regression A formula for the clustering-unit predictors of between clustering-unit relationships. This should be specified as in lm(), e.g.: ~ Kinship + Friendship
#' @param expected_ties In your latent network, of N_id by N_id nodes, about how many strong ties do you expect? This parameter helps stop reflection invariance. Default is to construct it automatically assuming sparsity: expected_ties = (0.15*N)^2.
#' @param stop_reflection_invariance If TRUE we add a penalty to the target: target += normal_lpdf(sum(p) | S, S^(1/penalty)). This prevents the backwards loading of p as 1-p, by forcing p to be sparse. The cost is a slower runtime.
#' @param penalty Controls the strength of shrinkage of sum(p) towards S. The default of 2 means that the sd of the regularizing priors is of size sqrt(S). Higher numbers force tighter coupling of sum(p) to S, by decreasing the sd.
#' @param prior_loadings must be a vector of 1s or -1s. These values determine the direction of loadings onto the latent network. The first element must be 1. After that, -1s mean that the given layer loads opposite of layer 1. 
#' @param mode A string giving the mode that stan should use to fit the model. "mcmc" via Stan is default and recommended, "numpyro" is substantially faster if you have a Python pipeline. For numpyro models,  mcmc_parameters will have float_type="x64" 
#' set as default. This helps the HMC run more smoothly, at the cost of speed. For some models, float_type="x32" runs much faster without introducing problems.  Other options are "optim", to
#' use the optimizer provided by Stan, and "vb" to run the variational inference routine provided by Stan. "optim" and "vb" are fast and can be used for test runs. To process their output, however,
#' users must be familar with [cmdstanr](https://mc-stan.org/users/interfaces/cmdstan). We recommend that users refer to the [Stan user manual](https://mc-stan.org/users/documentation/) for more information about the different modes that Stan can use. 
#' @param return_predicted_network Should predicted tie probabilities be returned? Requires large memory overhead, but can be used to check model fit.
#' @param mcmc_parameters A list of Stan parameters that often need to be tuned. Defaults set to: list(seed = 1, chains = 1, parallel_chains = 1, refresh = 1, iter_warmup = NULL, iter_sampling = NULL, max_treedepth = NULL, adapt_delta = NULL)
#' We recommend 1000 sampling and warmup iterations on a single chain for exploratory model fitting. For final runs, we recommend running 2 to 4 chains for twice as long. Be sure to check r_hat, effective sample size, and traceplots.
#' @param priors A labeled list of priors for the model. User are only permitted to edit the values. Distributions are fixed. 
#' @return A STRAND model object containing the data used, and the Stan results.
#' @export
#' @examples
#' \dontrun{
#' fit = fit_block_plus_social_relations_cu_model(data=model_dat,
#'                                             block_regression = ~ Ethnicity,
#'                                             focal_regression = ~ Age * NoFood,
#'                                             target_regression = ~ Age * NoFood,
#'                                             dyad_regression = ~ Relatedness + Friends * SameSex,
#'                                             cu_focal_regression = ~ Wealth,
#'                                             cu_target_regression = ~ Wealth,
#'                                             cu_within_regression = ~ Wealth,
#'                                             cu_between_regression = ~ Distance,
#'                                             mode="mcmc",
#'                                             mcmc_parameters = list(seed = 1, chains = 1, 
#'                                               parallel_chains = 1, refresh = 1, 
#'                                               iter_warmup = 100, iter_sampling = 100,
#'                                               max_treedepth = NULL, adapt_delta = NULL)
#'                                              )
#' }
#' 

fit_multiplex_model_dimension_reduction_cu = function(data,
                                    block_regression,
                                    focal_regression,
                                    target_regression,
                                    dyad_regression,
                                    cu_focal_regression,
                                    cu_target_regression,
                                    cu_within_regression,
                                    cu_between_regression,
                                    expected_ties = NULL,
                                    penalty = 1,
                                    prior_loadings = NULL,
                                    stop_reflection_invariance = FALSE,
                                    return_predicted_network = FALSE,
                                    mode="mcmc",
                                    mcmc_parameters = list(seed = 1, chains = 1, parallel_chains = 1, refresh = 1, 
                                                      iter_warmup = 500, iter_sampling = 500, 
                                                      max_treedepth = 12, adapt_delta = 0.95, 
                                                      chain_method = "vectorized", cores=1, init = 2),
                                    priors=NULL
                                    ){

    ############################################################################# Check inputs
    if(attributes(data)$class != "STRAND Data Object"){
        stop("fit_multiplex_model_dimension_reduction_cu() requires a data object of class: STRAND Data Object. Please use make_strand_data() to build your data list.")
    }

    if(!("Multiplex_Dimension_Reduction+CU" %in% attributes(data)$supported_models)){
        stop("The supplied data are not appropriate for a multiplex block plus social relations model with clustering unit effect. Please ensure that a list of >1 networks is provided as the output layer.")
    }

    if(data$N_individual_predictors==0 & focal_regression != ~ 1){
        stop("No individual covariate data has been provided. focal_regression must equal ~ 1 ")
    }

    if(data$N_individual_predictors==0 & target_regression != ~ 1){
        stop("No individual covariate data has been provided. target_regression must equal ~ 1 ")
    }

    if(data$N_dyadic_predictors==0 & dyad_regression != ~ 1){
        stop("No individual covariate data has been provided. dyad_regression must equal ~ 1 ")
    }

    if(data$N_block_predictors==0 & block_regression != ~ 1){
        stop("No block covariate data has been provided. block_regression must equal ~ 1 ")
    }

    if(data$N_individual_predictors_cu==0 & cu_focal_regression != ~ 1){
        stop("No individual clustering-unit covariate data has been provided. cu_focal_regression must equal ~ 1 ")
    }

    if(data$N_individual_predictors_cu==0 & cu_target_regression != ~ 1){
        stop("No individual clustering-unit covariate data has been provided. cu_target_regression must equal ~ 1 ")
    }

    if(data$N_individual_predictors_cu==0 & cu_within_regression != ~ 1){
        stop("No individual clustering-unit covariate data has been provided. cu_within_regression must equal ~ 1 ")
    }

    if(data$N_dyadic_predictors_cu==0 & cu_between_regression != ~ 1){
        stop("No dyadic clustering-unit covariate data has been provided. cu_between_regression must equal ~ 1 ")
    }

    if(attributes(data)$directed == "undirected" & (focal_regression != target_regression) ){
        warning("You have an undirected outcome, but focal_regression and target_regression are not equal.
        In undirected models, these should be the same. Rethink your model.")
    }

    if(is.null(prior_loadings)){
     stop("prior_loadings must be a vector of 1s and -1s indicating conceptually how the network layers should load relative to each other. It must match the number of network layers.")
    } 

    if(prior_loadings[1] != 1){
     stop("prior_loadings must be a vector of 1s and -1s indicating conceptually how the network layers should load relative to each other. It must match the number of network layers. The first cell must be 1.")
    } 

    if(data$N_responses != length(prior_loadings)){
        stop("prior_loadings must be a vector of 1s and -1s indicating conceptually how the network layers should load relative to each other. It must match the number of network layers.")
    }
    

    ############################################################################# Prepare data and parse formulas
     ind_names = colnames(data$individual_predictors)
     dyad_names = names(data$dyadic_predictors)

     ind_names_cu = colnames(data$individual_predictors_cu)
     dyad_names_cu = names(data$dyadic_predictors_cu)

     ################################################################ Dyad model matrix
     if(data$N_dyadic_predictors>0){
     dyad_dims = c(data$N_id, data$N_id, length(dyad_names))

     dyad_dat = list()
     for(i in 1:dyad_dims[3]){
      dyad_dat[[i]] = c(data$dyadic_predictors[[i]])
     }

     #dyad_dat = do.call(rbind.data.frame, dyad_dat)
     dyad_dat = do.call(data.frame, dyad_dat)
     colnames(dyad_dat) = dyad_names
     dyad_model_matrix = model_matrix_strand(dyad_regression, dyad_dat, "dyad_regression")

     dyad_dat_out = array(NA, c(dyad_dims[1], dyad_dims[2], ncol(dyad_model_matrix)))
     for(i in 1:ncol(dyad_model_matrix)){
      dyad_dat_out[,,i] = matrix(dyad_model_matrix[,i], nrow=dyad_dims[1], ncol=dyad_dims[2])
     }

     dimnames(dyad_dat_out)[[3]] = colnames(dyad_model_matrix)
     data$dyad_set = dyad_dat_out
     } else{
      data$dyad_set = array(1, c(data$N_id, data$N_id, 1))
     }

    ################################################################ CU Dyad model matrix
     if(data$N_dyadic_predictors_cu>0){
     dyad_dims_cu = c(data$N_cu, data$N_cu, length(dyad_names_cu))

     dyad_dat_cu = list()
     for(i in 1:dyad_dims_cu[3]){
      dyad_dat_cu[[i]] = c(data$dyadic_predictors_cu[[i]])  
     }

     dyad_dat_cu = as.data.frame(do.call(cbind, dyad_dat_cu))
     colnames(dyad_dat_cu) = dyad_names_cu
     dyad_model_matrix_cu = model_matrix_strand(cu_between_regression, dyad_dat_cu, "cu_between_regression")

     dyad_dat_out_cu = array(NA, c(dyad_dims_cu[1], dyad_dims_cu[2], ncol(dyad_model_matrix_cu)))
     for(i in 1:ncol(dyad_model_matrix_cu)){
      dyad_dat_out_cu[,,i] = matrix(dyad_model_matrix_cu[,i], nrow=dyad_dims_cu[1], ncol=dyad_dims_cu[2])  
     }

     dimnames(dyad_dat_out_cu)[[3]] = colnames(dyad_model_matrix_cu)
     data$cu_between_set = dyad_dat_out_cu
     } else{
      data$cu_between_set = array(1, c(data$N_cu, data$N_cu, 1))
     }

     ################################################################ Individual model matrix
     if(data$N_individual_predictors>0){
      data$focal_set = model_matrix_strand(focal_regression, data$individual_predictors, "focal_regression")
      data$target_set = model_matrix_strand(target_regression, data$individual_predictors, "target_regression")
     } else{
      data$focal_set = matrix(1,nrow=data$N_id, ncol=1)
      data$target_set = matrix(1,nrow=data$N_id, ncol=1)
     }

    data$N_params = c(ncol(data$focal_set), ncol(data$target_set), dim(data$dyad_set)[3])

    ################################################################ CU Individual model matrix
     if(data$N_individual_predictors_cu>0){
      data$cu_focal_set = model_matrix_strand(cu_focal_regression, data$individual_predictors_cu, "cu_focal_regression")
      data$cu_target_set = model_matrix_strand(cu_target_regression, data$individual_predictors_cu, "cu_target_regression")
      data$cu_within_set = model_matrix_strand(cu_within_regression, data$individual_predictors_cu, "cu_within_regression")
     } else{
      data$cu_focal_set = matrix(1,nrow=data$N_cu, ncol=1)
      data$cu_target_set = matrix(1,nrow=data$N_cu, ncol=1)
      data$cu_within_set = matrix(1,nrow=data$N_cu, ncol=1)
     }
    
    data$N_params_cu = c(ncol(data$cu_focal_set), ncol(data$cu_target_set), ncol(data$cu_within_set), dim(data$cu_between_set)[3])

    ################################################################ Block model matrix
     if(data$N_block_predictors>0){
      data$block_set = model_matrix_strand(block_regression , data$block_predictors, "block_regression")
     } else{
      data$block_set = as.array(matrix(1, nrow=data$N_id, ncol=1))
      colnames(data$block_set) = "(Intercept)"
     }

     data$N_group_vars = ncol(data$block_set)
     data$N_groups_per_var = rep(NA, data$N_group_vars)

     for(i in 1:data$N_group_vars){
      data$N_groups_per_var[i] = length(unique(data$block_set[,i]))
     }

     data$N_groups_per_var = as.array(data$N_groups_per_var)

     data$max_N_groups = max(data$N_groups_per_var)

    ############### Priors
    data$export_network = ifelse(return_predicted_network==TRUE, 1, 0)

    data$penalty_raw = penalty

    if(is.null(priors)){
      data$priors =  make_priors()
      } else{
      data$priors = priors
      }

    if(stop_reflection_invariance==TRUE){
     if(is.null(expected_ties)){
     stop("If stop_reflection_invariance is TRUE, you must give a prior estimate of expected_ties.")
     } 

     data$stop_reflection_invariance = 1
     data$expected_ties = expected_ties
    } else{
     data$stop_reflection_invariance = 0 
     data$expected_ties = 1 # scrap   
    }

    data$prior_loadings = prior_loadings

    ############################################################################# Fit model
    mcmc_parameters = merge_mcmc_parameters(mcmc_parameters)
    
    start_time = Sys.time()
    if(! mode %in% c("mcmc", "vb", "optim", "numpyro") ){
     stop("Must supply a legal mode value: mcmc, vb, optim, or numpyro.")
    }
    

    if(mode != 'numpyro'){
      model = cmdstanr::cmdstan_model(paste0(path.package("STRAND"),"/","block_plus_social_relations_model_multiplex_dimension_reduction_cu.stan"))
    }

    data$individual_predictors = NULL
    data$dyadic_predictors = NULL
    data$block_predictors = NULL
    data$individual_predictors_cu = NULL
    data$dyadic_predictors_cu = NULL

    if(mode=="mcmc"){
      fit = model$sample(
        data = unclass(data),
        seed = mcmc_parameters$seed,
        chains = mcmc_parameters$chains,
        parallel_chains = mcmc_parameters$parallel_chains,
        refresh = mcmc_parameters$refresh,
        iter_warmup = mcmc_parameters$iter_warmup,
        iter_sampling = mcmc_parameters$iter_sampling,
        max_treedepth = mcmc_parameters$max_treedepth,
        adapt_delta = mcmc_parameters$adapt_delta,
        init = mcmc_parameters$init
        )
       }

    if(mode=="vb"){
     print("Variational inference is fast, but not always dependable. We recommend using vb only for test runs.")
     fit = model$pathfinder(data = unclass(data))
     }

    if(mode=="optim"){
     print("Optimazation is fast, but not always dependable. We recommend using optim only for test runs.")
     fit = model$optimize(data = unclass(data), seed = 123)
     }

    if(mode=="numpyro"){
      print("The NumPyro back-end is a new option, we recommend cross-checking final model fits against Stan models fit with 'mcmc'.")
      print("In particular, we have noticed a higher frequency of stuck chains. Be sure to check ESS and rhat values post-fitting.")
      
      fit = fit_multiplex_dimension_reduction_cu_with_numpyro(data, mcmc_parameters)
    }
    
    # Return results
    end_time = Sys.time()
    bob = list(data=data, fit=fit, return_predicted_network=return_predicted_network, 
               start_time = start_time, end_time = end_time, 
               fit_duration = end_time-start_time)

    attr(bob, "class") = "STRAND Model Object"
    attr(bob, "fit_type") = mode
    attr(bob, "model_type") = "Multiplex_Dimension_Reduction+CU"

    return(bob)
}
