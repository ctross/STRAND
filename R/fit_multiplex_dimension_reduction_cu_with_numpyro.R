#' A NumPyro implementation of the STRAND latent-network SRM
#'
#' @param data A STRAND data object.
#' @param mcmc_parameters A parameter list to control NUTS sampling. NumPyro uses the same control set as Stan.
#' @return A NumPyro results object.
#' @export
#' @examples
#' \dontrun{
#' res = fit_multiplex_dimension_reduction_cu_with_numpyro(data, mcmc_parameters)
#' }
#'

fit_multiplex_dimension_reduction_cu_with_numpyro = function(
    data,
    mcmc_parameters = mcmc_parameters
){

########################### Input checks   
 if(data$link_mode == 2){stop("NumPyro back-end only supports logit links in the SRM. Fit with Stan using 'mcmc' if you want a probit model.")}             
  if(!mcmc_parameters$jax_device_type %in% c("cuda", "gpu", "cpu")){stop("JAX device type must be 'cpu', 'gpu', or 'cuda'.")}            
 
 mcmc_parameters = merge_mcmc_parameters(mcmc_parameters)

 # Import numpy, jax, numpyro, and numpyro.distributions
  create_strand_venv(rebuild = FALSE, verbose = TRUE, mcmc_parameters)

  if(mcmc_parameters$jax_device_type=="cpu"){
    reticulate::py_require(mcmc_parameters$cpu_versions)
  }

  if(mcmc_parameters$jax_device_type %in% c("cuda", "gpu")){
    reticulate::py_require(mcmc_parameters$gpu_versions)
  }

  np = reticulate::import("numpy")
  jax = reticulate::import("jax")
  numpyro = reticulate::import("numpyro")

  jax$config$update("jax_platforms", mcmc_parameters$jax_device_type)
  
  if(mcmc_parameters$float_type=="x64"){
     numpyro$enable_x64(TRUE)
  } else{
     numpyro$enable_x64(FALSE)
  }
 
  dist = reticulate::import("numpyro.distributions")
  jnp = reticulate::import("jax.numpy")
  numpyro_init = reticulate::import("numpyro.infer.initialization")

  # Verify x64 actually took effect and that the device is correct
  current_dtype = as.character(jnp$zeros(1L)$dtype)
  if(current_dtype != "float64"){
    print(paste0(
      "Failed to enable x64 precision in JAX/NumPyro. ",
      "Got dtype '", current_dtype, "' instead of 'float64'. ",
      "This usually happens if you request faster 32bit floats, of if jax.numpy or another jax-based module ",
      "was imported/used before numpyro$enable_x64() was called ",
      "(possibly in a prior reticulate session that is still active). ",
      "If you aren't expecting this note, try restarting R."
    ))
  }  else{
    print("Active JAX float type: x64")
  }

   print(paste0("Active JAX back-end: ", jax$default_backend()))
   print("Active JAX devices:")
   print(jax$devices())
  
  numpyro_bsrm_model = NULL
  reticulate::source_python(paste0(path.package("STRAND"),"/","numpyro_multiplex_dimension_reduction_cu.py"))  

########################### NumPyro backend prep
  dyadic_block_set = block_set_to_dyadic_block_set(data$block_set, data$priors)
  block_mu = dyadic_block_set[[2]]
  block_sigma = dyadic_block_set[[3]]
  long_focal_set = focal_set_to_long(data$focal_set)
  long_target_set = target_set_to_long(data$target_set)
  long_dyad_set = dyadic_set_to_long(data$dyad_set)
  long_block_set = dyadic_set_to_long(dyadic_block_set[[1]])
  long_outcome_set = dyadic_set_to_long(data$outcomes)
  long_exposure_set = dyadic_set_to_long(data$exposure)
  long_mask_set = dyadic_set_to_long(ifelse(data$mask==1, 0, 1)) 
  long_ids = make_dyadic_edgelist(nrow(data$focal_set))
  long_cu_ids = cu_edgelist_from_dyadic_edgelist(make_dyadic_edgelist(nrow(data$focal_set)),data$CU) 

  ###################################### CU prep
  long_focal_cu_set = focal_set_to_long(cu_to_indiv_map(data$N_id, data$CU, data$cu_focal_set))
  long_target_cu_set = target_set_to_long(cu_to_indiv_map(data$N_id, data$CU, data$cu_target_set))
  long_between_cu_set = dyadic_set_to_long(cu_to_dyad_map(data$N_id, data$CU, data$cu_between_set))
  long_within_cu_set = within_set_to_long(base_data=focal_set_to_long(cu_to_indiv_map(data$N_id, data$CU, data$cu_within_set)), 
                                          within_filter=ifelse(long_between_cu_set[,,1]==1,0,1))

  #####################################
  # Convert to numpy arrays
  long_focal_set_np = np$array(long_focal_set)
  long_target_set_np = np$array(long_target_set)
  long_dyad_set_np = np$array(long_dyad_set)
  long_block_set_np = np$array(long_block_set)
  long_focal_set_cu_np = np$array(long_focal_cu_set)
  long_target_set_cu_np = np$array(long_target_cu_set)
  long_within_set_cu_np = np$array(long_within_cu_set)
  long_between_set_cu_np = np$array(long_between_cu_set)
  long_outcome_set_np = np$array(aperm(long_outcome_set, perm = c(3,1,2)))
  long_exposure_set_np = np$array(aperm(long_exposure_set, perm = c(3,1,2)))
  long_mask_set_np = np$array(aperm(long_mask_set, perm = c(3,1,2)))
  block_mu_np = np$array(block_mu)
  block_sigma_np = np$array(block_sigma)

  long_ids_np = np$array(
   cbind(as.integer(long_ids[,1]), as.integer(long_ids[,2]))-1,
   dtype = np$int32
   )

  long_cu_ids_np = np$array(
   cbind(as.integer(long_cu_ids[,1]), as.integer(long_cu_ids[,2]))-1,
   dtype = np$int32
   )

  long_ids_int = np$array(long_ids_np, np$int32)
  long_ids_int = jnp$astype(long_ids_int, jnp$int32)

  long_cu_ids_int = np$array(long_cu_ids_np, np$int32)
  long_cu_ids_int = jnp$astype(long_cu_ids_int, jnp$int32)

  N_dyads = as.integer(dim(long_focal_set)[1])
  N_dyads_cu = as.integer(choose(data$N_cu,2))
  N_id = as.integer(data$N_id)
  N_cu = as.integer(data$N_cu)
  N_layers = as.integer(dim(long_outcome_set_np)[1])

  N_var_focal = as.integer(dim(long_focal_set)[3])
  N_var_target = as.integer(dim(long_target_set)[3])
  N_var_dyad = as.integer(dim(long_dyad_set)[3])
  N_var_block = as.integer(dim(long_block_set_np)[3])

  N_var_cu_focal = as.integer(dim(long_focal_cu_set)[3])
  N_var_cu_target = as.integer(dim(long_target_cu_set)[3])
  N_var_cu_between = as.integer(dim(long_between_cu_set)[3])
  N_var_cu_within = as.integer(dim(long_within_cu_set)[3])

  A_F = rep(1, N_var_focal)
  A_T = rep(1, N_var_target)
  A_D = rep(1, N_var_dyad)

  A_F_cu = rep(1, N_var_cu_focal)
  A_T_cu = rep(1, N_var_cu_target)
  A_B_cu = rep(1, N_var_cu_between)
  A_W_cu = rep(1, N_var_cu_within)

  A_F_cu[1] = A_T_cu[1] = A_B_cu[1] = A_W_cu[1] = A_D[1] = A_F[1] = A_T[1] = 0 
  A_F = np$array(A_F)
  A_T = np$array(A_T)
  A_D = np$array(A_D)

  A_F_cu = np$array(A_F_cu)
  A_T_cu = np$array(A_T_cu)
  A_B_cu = np$array(A_B_cu)
  A_W_cu = np$array(A_W_cu)

  prior_loadings = np$array(data$prior_loadings)

  priors_np = np$array(data$priors, dtype = np$float32)

  prior_12_1 = as.numeric(priors_np[12L,1L])
  prior_12_2 = as.numeric(priors_np[12L,2L])

  prior_13_1 = as.numeric(priors_np[13L,1L])
  prior_13_2 = as.numeric(priors_np[13L,2L])

  prior_14_1 = as.numeric(priors_np[14L,1L])
  prior_14_2 = as.numeric(priors_np[14L,2L])

  prior_15_1 = as.numeric(priors_np[15L,1L])
  prior_15_2 = as.numeric(priors_np[15L,2L])

  prior_16_1 = as.numeric(priors_np[16L,1L])
  prior_16_2 = as.numeric(priors_np[16L,2L])

  prior_17_1 = as.numeric(priors_np[17L,1L])

  prior_18_1 = as.numeric(priors_np[18L,1L])

  prior_23_1 = as.numeric(priors_np[23L,1L])
  prior_23_2 = as.numeric(priors_np[23L,2L])

  S = np$array(as.numeric(data$expected_ties))
  penalty = np$array(as.numeric(S^(1/as.numeric(data$penalty_raw))))

  outcome_mode = as.integer(data$outcome_mode)
  export_network = as.integer(data$export_network)
  stop_reflection_invariance = as.integer(data$stop_reflection_invariance)


  mcmc_key = jax$random$PRNGKey(as.integer(mcmc_parameters$seed))
  numpyro$set_host_device_count(n=as.integer(mcmc_parameters$cores))

  MCMC = reticulate::import("numpyro.infer")$MCMC
  NUTS = reticulate::import("numpyro.infer")$NUTS

  kernel = NUTS(numpyro_bsrm_model,
                target_accept_prob = mcmc_parameters$adapt_delta,
                max_tree_depth = as.integer(mcmc_parameters$max_treedepth),
                init_strategy=numpyro_init$init_to_uniform(radius=mcmc_parameters$init))

  mcmc = MCMC(kernel,
        num_warmup = as.integer(mcmc_parameters$iter_warmup),
        num_samples = as.integer(mcmc_parameters$iter_sampling),
        num_chains = as.integer(mcmc_parameters$chains),
        chain_method = mcmc_parameters$chain_method)

  mcmc$run(mcmc_key, np, jax, numpyro, dist, jnp, 
         outcome_mode, export_network,
         jnp$array(long_outcome_set_np), 
         jnp$array(long_exposure_set_np), 
         jnp$array(long_mask_set_np), 
         jnp$array(long_ids_int), 
         jnp$array(long_cu_ids_int), 
         jnp$array(block_mu_np), 
         jnp$array(block_sigma_np), 
         jnp$array(prior_12_1), jnp$array(prior_12_2), 
         jnp$array(prior_13_1), jnp$array(prior_13_2), 
         jnp$array(prior_14_1), jnp$array(prior_14_2),
         jnp$array(prior_15_1), jnp$array(prior_15_2), 
         jnp$array(prior_16_1), jnp$array(prior_16_2), 
         jnp$array(prior_17_1), 
         jnp$array(prior_18_1), 
         jnp$array(S), 
         jnp$array(penalty), 
         stop_reflection_invariance,
         jnp$array(prior_23_1), jnp$array(prior_23_2),
         jnp$array(long_focal_set_np), 
         jnp$array(long_target_set_np), 
         jnp$array(long_dyad_set_np), 
         jnp$array(long_block_set_np),  
         jnp$array(long_focal_set_cu_np), 
         jnp$array(long_target_set_cu_np), 
         jnp$array(long_within_set_cu_np), 
         jnp$array(long_between_set_cu_np),
         N_dyads, N_dyads_cu, N_id, N_cu,
         N_var_focal, N_var_target, N_var_dyad, N_var_block, 
         N_var_cu_focal, N_var_cu_target, N_var_cu_within, N_var_cu_between, N_layers,
         jnp$array(A_F), jnp$array(A_T), jnp$array(A_D),
         jnp$array(A_F_cu), jnp$array(A_T_cu), jnp$array(A_W_cu), jnp$array(A_B_cu), jnp$array(prior_loadings)
         )

  return(mcmc)
}








    

   
