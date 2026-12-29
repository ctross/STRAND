#' Organize Stan or NumPyro output and provide summaries of model parameters
#' 
#' This is a function to organize Stan or NumPyro output and provide summaries of key model parameters.
#'
#' @param input A STRAND model object, obtained by fitting a combined stochastic block and social relations model with clustering units.
#' @param include_samples An indicator for the user to specify if raw samples should be returned also, or if only the summary statistics should be returned. Samples can take up a lot of space.
#' @param HPDI Highest Posterior Density Interval. Ranges in (0,1).
#' @return A STRAND results object including summary table, a summary list, and samples. NOTE: rhat and ess returned here come from a vectorized version of the MCMC samples. Final checks should be done by inspecting the multi-chain metrics in the "fit" object.  
#' @export
#' @examples
#' \dontrun{
#' res = summarize_multiplex_dimension_reduction_cu_results(input = fit)
#' }
#'

summarize_multiplex_dimension_reduction_cu_results = function(input, include_samples=TRUE, HPDI=0.9){
    if(attributes(input)$class != "STRAND Model Object"){
        stop("summarize_multiplex_dimension_reduction_cu_results() requires a fitted object of class: STRAND Model Object. Please use fit_multiplex_model_dimension_reduction_cu() to run your model.")
    }

    ###################################################### Check input 
    outcome_mode = input$data$outcome_mode 

    if(attr(input, "fit_type")=="numpyro"){
        numpyro = TRUE
    }else{
        numpyro = FALSE
            if(attributes(input)$fit_type != "mcmc"){
            if(attributes(input)$fit_type == "vb"){
         warning("Final, publication-ready model fits for STRAND models should always be produced using MCMC! Variational inference via Pathfinder can be used in Stan
              during experimental model runs, but final inferences should be based on MCMC sampling. In our tests, Pathfinder results are decently similar to MCMC results, 
              but often failed to recover strong true effects. ")  
         } else{
         stop("Fitted results can only be reorganized for STRAND model objects fit using MCMC. Variational inference or optimization can be used in Stan
              during experimental model runs, but final inferences should be based on MCMC sampling.")  
      }    
     }
    }

    ################### Network model parameters
    if(numpyro==FALSE){
    stanfit = posterior::as_draws_rvars(input$fit$draws())

    sr_sigma = posterior::draws_of(stanfit$"sr_sigma")
    sr_L = posterior::draws_of(stanfit$"sr_L") 
    sr_raw = posterior::draws_of(stanfit$"sr_raw")

    cu_sr_sigma = posterior::draws_of(stanfit$"cu_sr_sigma")
    cu_sr_L = posterior::draws_of(stanfit$"cu_sr_L") 
    cu_sr_raw = posterior::draws_of(stanfit$"cu_sr_raw")
    cu_within_mu = posterior::draws_of(stanfit$"cu_within_mu")
    G_cu_corr = posterior::draws_of(stanfit$"G_cu_corr")

    dr_L = posterior::draws_of(stanfit$"dr_L")
    dr_raw = posterior::draws_of(stanfit$"dr_raw") 
    dr_sigma = posterior::draws_of(stanfit$"dr_sigma")

    cu_dr_L = posterior::draws_of(stanfit$"cu_dr_L")
    cu_dr_raw = posterior::draws_of(stanfit$"cu_dr_raw") 
    cu_dr_sigma = posterior::draws_of(stanfit$"cu_dr_sigma")

    error_sigma = posterior::draws_of(stanfit$"error_sigma")

    alpha = posterior::draws_of(stanfit$"alpha")
    
    if(dim(input$data$block_set)[2]>0)
    block_effects = posterior::draws_of(stanfit$"block_effects")

    if(dim(input$data$focal_set)[2]>1)
    focal_effects = posterior::draws_of(stanfit$"focal_effects") 

    if(dim(input$data$target_set)[2]>1)
    target_effects = posterior::draws_of(stanfit$"target_effects")  

    if(dim(input$data$dyad_set)[3]>1)
    dyad_effects = posterior::draws_of(stanfit$"dyad_effects")

    if(dim(input$data$cu_focal_set)[2]>1)
    cu_focal_effects = posterior::draws_of(stanfit$"cu_focal_effects") 

    if(dim(input$data$cu_target_set)[2]>1)
    cu_target_effects = posterior::draws_of(stanfit$"cu_target_effects")  

    if(dim(input$data$cu_within_set)[2]>1)
    cu_within_effects = posterior::draws_of(stanfit$"cu_within_effects")  

    if(dim(input$data$cu_between_set)[3]>1)
    cu_between_effects = posterior::draws_of(stanfit$"cu_between_effects")
      }

    ################### Network model parameters numpyro
    if(numpyro==TRUE){
    samps = convert_posterior(input$fit$get_samples())

    sr_sigma = samps$sr_sigma
    sr_L = samps$sr_L 
    sr_raw = aperm(samps$sr_raw, perm = c(1, 3, 2))

    dr_L = samps$dr_L 

    if(input$data$export_network==1){
     dr_raw = long_to_dyadic_set(aperm(samps$dr_raw, perm = c(1, 3, 2)), input$data$N_id)
     } else{
       dr_raw = NULL 
     }

    dr_sigma = matrix(samps$dr_sigma, ncol = 1)

    alpha_1 = samps$alpha
    alpha_2 = samps$beta

    alpha = array(NA, c(dim(alpha_1)[1], dim(alpha_1)[2], 2))

    alpha[,,1] = alpha_1
    alpha[,,2] = alpha_2

    error_sigma = matrix(samps$error_sigma , ncol = dim(alpha_1)[1])   

    cu_sr_sigma = samps$cu_sr_sigma
    cu_sr_L = samps$cu_sr_L 
    cu_sr_raw = aperm(samps$cu_sr_raw, perm = c(1, 3, 2))

    G_cu_corr = samps$G_cu_corr 

    cu_within_mu = matrix(samps$cu_within_mu , ncol = 1)  

    cu_dr_L = samps$cu_dr_L 
    cu_dr_raw = long_to_dyadic_set(aperm(samps$cu_dr_raw, perm = c(1, 3, 2)), input$data$N_cu)
    cu_dr_sigma = matrix(samps$cu_dr_sigma, ncol = 1)
     
    if(dim(input$data$block_set)[2]>0)
    block_effects = samps$block_effects

    if(dim(input$data$focal_set)[2]>1){
      focal_effects = samps$focal_effects
      focal_effects = focal_effects[, -1, drop = FALSE]
    }

    if(dim(input$data$target_set)[2]>1){
      target_effects = samps$target_effects
      target_effects = target_effects[, -1, drop = FALSE]
    }

    if(dim(input$data$dyad_set)[3]>1){
      dyad_effects = samps$dyad_effects
      dyad_effects = dyad_effects[, -1, drop = FALSE]
    }

    if(dim(input$data$cu_focal_set)[2]>1){
      cu_focal_effects = samps$cu_focal_effects
      cu_focal_effects = cu_focal_effects[, -1, drop = FALSE]
    }

    if(dim(input$data$cu_target_set)[2]>1){
      cu_target_effects = samps$cu_target_effects
      cu_target_effects = cu_target_effects[, -1, drop = FALSE]
    }

    if(dim(input$data$cu_within_set)[2]>1){
      cu_within_effects = samps$cu_within_effects
      cu_within_effects = cu_within_effects[, -1, drop = FALSE]
    }

    if(dim(input$data$cu_between_set)[3]>1){
      cu_between_effects = samps$cu_between_effects
      cu_between_effects = cu_between_effects[, -1, drop = FALSE]
    }
    
      }  

    ################### Get index data for block-model samples
    block_indexes = c()
    block_indexes[1] = 0
    for(q in 1:input$data$N_group_vars){ 
    block_indexes[1+q] = input$data$N_groups_per_var[q]*input$data$N_groups_per_var[q] + block_indexes[q]
    }

    ################### Convert the block-model effects into an array form
    B = list()
    for(q in 1:input$data$N_group_vars){
      B[[q]] = array(NA, c(dim(block_effects)[1], input$data$N_groups_per_var[q], input$data$N_groups_per_var[q]  ))

      for(s in 1:dim(block_effects)[1]){
       B[[q]][s,,] =  array(block_effects[s,(block_indexes[q]+1):(block_indexes[q+1])], c(input$data$N_groups_per_var[q], input$data$N_groups_per_var[q]))
      }
    }   

    srm_samples = list(
            loadings=alpha,

            block_parameters=B,

            focal_target_sd=sr_sigma,
            focal_target_L=sr_L,
            focal_target_random_effects=sr_raw,

            dyadic_sd = dr_sigma,
            dyadic_L = dr_L,
            dyadic_random_effects=dr_raw,
            error_sd = error_sigma,

            cu_focal_target_sd = cu_sr_sigma,
            cu_focal_target_L = cu_sr_L,
            cu_focal_target_random_effects = cu_sr_raw,
            cu_within_cu_offset = cu_within_mu,
            G_cu_corr=G_cu_corr,
            
            cu_dyadic_sd = cu_dr_sigma,
            cu_dyadic_L = cu_dr_L,
            cu_dyadic_random_effects = cu_dr_raw            
        )

    if(dim(input$data$focal_set)[2]>1)
    srm_samples$focal_coeffs = focal_effects

    if(dim(input$data$target_set)[2]>1)
    srm_samples$target_coeffs = target_effects

    if(dim(input$data$dyad_set)[3]>1)
    srm_samples$dyadic_coeffs = dyad_effects


    if(dim(input$data$cu_focal_set)[2]>1)
    srm_samples$cu_focal_coeffs = cu_focal_effects

    if(dim(input$data$cu_target_set)[2]>1)
    srm_samples$cu_target_coeffs = cu_target_effects

    if(dim(input$data$cu_within_set)[2]>1)
    srm_samples$cu_within_effects = cu_within_effects

    if(dim(input$data$cu_between_set)[3]>1)
    srm_samples$cu_between_effects = cu_between_effects



    samples = list(srm_model_samples=srm_samples)
 
    if(input$data$export_network == 1){
     if(numpyro==FALSE){
        samples$predicted_network_sample = posterior::draws_of(stanfit$"p")
        }
     if(numpyro==TRUE){
        samples$predicted_network_sample = long_to_dyadic_set(samps$p, input$data$N_id)
        }
    }  


    ###################################################### Create summary stats 
     results_list = list()

    ################### SRM model
     Q1 = dim(input$data$focal_set)[2]-1
     Q2 = dim(input$data$target_set)[2]-1
     Q3 = dim(input$data$dyad_set)[3]-1

     Q1_cu = dim(input$data$cu_focal_set)[2]-1
     Q2_cu = dim(input$data$cu_target_set)[2]-1
     Q3_cu = dim(input$data$cu_between_set)[3]-1
     Q4_cu = dim(input$data$cu_within_set)[2]-1

     results_srm_focal = matrix(NA, nrow=(1+Q1) , ncol=10)
     results_srm_target = matrix(NA, nrow=(1+Q2) , ncol=10)
     results_srm_dyadic = matrix(NA, nrow=(1+Q3) , ncol=10)

     results_srm_focal_cu = matrix(NA, nrow=(1+Q1_cu) , ncol=10)
     results_srm_target_cu = matrix(NA, nrow=(1+Q2_cu) , ncol=10)
     results_srm_between_cu = matrix(NA, nrow=(1+Q3_cu) , ncol=10)
     results_srm_within_cu = matrix(NA, nrow=(1+Q4_cu) , ncol=10)

     results_srm_loadings = matrix(NA, nrow=(input$data$N_responses*3) , ncol=10)

    ######### Calculate all loadings
    for(m in 1:input$data$N_responses){
     results_srm_loadings[m,] = sum_stats(paste0("base-rate, ", attr(input$data,"layer_names")[m] ), samples$srm_model_samples$loadings[,m,1], HPDI)
    }

    for(m in 1:input$data$N_responses){
     results_srm_loadings[m + input$data$N_responses,] = sum_stats(paste0("loading strength, ", attr(input$data,"layer_names")[m] ), samples$srm_model_samples$loadings[,m,2], HPDI)
    }

    for(q in 1:input$data$N_responses){
        if(outcome_mode == 4){
        results_srm_loadings[2*input$data$N_responses + q,] = sum_stats(paste0("error sd, ", attr(input$data,"layer_names")[q]), c(samples$srm_model_samples$error_sd[,q]), HPDI)
        } else{
        results_srm_loadings[2*input$data$N_responses + q,] = c(paste0("error sd, ", attr(input$data,"layer_names")[q]), rep(NA,9))     
        }
      }

     results_list[[1]] = results_srm_loadings

    ######### Calculate all focal effects
     results_srm_focal[1,] = sum_stats("focal effects sd", samples$srm_model_samples$focal_target_sd[,1], HPDI)
     if(Q1>0){
     coeff_names = colnames(input$data$focal_set)[-1]
        for(i in 1:Q1){
     results_srm_focal[1+i,] = sum_stats(paste0("focal effects coeffs (out-degree), ", coeff_names[i] ), samples$srm_model_samples$focal_coeffs[,i], HPDI)
        }
      }

      results_list[[2]] = results_srm_focal

    ######### Calculate all target effects
     results_srm_target[1,] = sum_stats("target effects sd", samples$srm_model_samples$focal_target_sd[,2], HPDI)
     if(Q2>0){
     coeff_names = colnames(input$data$target_set)[-1]
        for(i in 1:Q2){
     results_srm_target[1+i,] = sum_stats(paste0("target effects coeffs (in-degree), ", coeff_names[i] ), samples$srm_model_samples$target_coeffs[,i], HPDI)
        }
      }

      results_list[[3]] = results_srm_target

    ######### Calculate all dyad effects
     results_srm_dyadic[1,] = sum_stats("dyadic effects sd", c(samples$srm_model_samples$dyadic_sd), HPDI)
     if(Q3>0){
     coeff_names = dimnames(input$data$dyad_set)[[3]][-1]
        for(i in 1:Q3){
     results_srm_dyadic[1+i,] = sum_stats(paste0("dyadic effects coeffs, ", coeff_names[i] ), samples$srm_model_samples$dyadic_coeffs[,i], HPDI)
        }
      }
     results_list[[4]] = results_srm_dyadic

######### Calculate all block effects
     results_srm_base = matrix(NA, nrow = 2 + dim(block_effects)[2], ncol=10)
     results_srm_base[1,] = sum_stats("focal-target effects rho (generalized reciprocity)", samples$srm_model_samples$focal_target_L[,2,1], HPDI)
     results_srm_base[2,] = sum_stats("dyadic effects rho (dyadic reciprocity)", samples$srm_model_samples$dyadic_L[,2,1], HPDI)
       
     group_ids_character_df = cbind(rep("Any",input$data$N_id),attr(input$data, "group_ids_character"))

     if(is.null(colnames(group_ids_character_df))){
        colnames(group_ids_character_df) = paste0("(NoBlockingVars)", 1:ncol(group_ids_character_df))
     }
     
     colnames(group_ids_character_df)[1] = "(Intercept)"

     in_IDs = colnames(input$data$block_set)
     all_IDs = colnames(group_ids_character_df)
     group_ids_character_df = group_ids_character_df[,match(in_IDs, all_IDs), drop = FALSE]

     group_id_levels = append("Any", attr(input$data, "group_ids_levels"), 1)
     names(group_id_levels)[1]= "(Intercept)"
     
     ticker = 0
     for(q in 1:input$data$N_group_vars){
      group_ids_character = levels(factor(group_ids_character_df[,q]))
      test_sorting = group_id_levels[[which(names(group_id_levels) == colnames(group_ids_character_df)[q])]]
      if(all(group_ids_character==test_sorting)==FALSE){
        stop("Factors not sorted correctly.")
      }

      for(b1 in 1:input$data$N_groups_per_var[q]){
      for(b2 in 1:input$data$N_groups_per_var[q]){
       ticker = ticker + 1  
      results_srm_base[ 2 + ticker,] = sum_stats(paste0("offset, ", group_ids_character[b1], " to ", group_ids_character[b2]), 
                                                                         samples$srm_model_samples$block_parameters[[q]][,b1,b2], HPDI)
     }}

     }
     
     results_list[[5]] = results_srm_base

     ######### Calculate all cu focal effects
     results_srm_focal_cu[1,] = sum_stats("Cluster-unit focal effects sd", samples$srm_model_samples$cu_focal_target_sd[,1], HPDI)
     if(Q1_cu>0){
     coeff_names = colnames(input$data$cu_focal_set)[-1]
        for(i in 1:Q1_cu){
     results_srm_focal_cu[1+i,] = sum_stats(paste0("Cluster-unit focal effects coeffs (out-degree), ", coeff_names[i] ), samples$srm_model_samples$cu_focal_coeffs[,i], HPDI)
        }
      }

      results_list[[6]] = results_srm_focal_cu

    ######### Calculate all cu target effects
     results_srm_target_cu[1,] = sum_stats("Cluster-unit target effects sd", samples$srm_model_samples$cu_focal_target_sd[,2], HPDI)
     if(Q2_cu>0){
     coeff_names = colnames(input$data$cu_target_set)[-1]
        for(i in 1:Q2_cu){
     results_srm_target_cu[1+i,] = sum_stats(paste0("Cluster-unit target effects coeffs (in-degree), ", coeff_names[i] ), samples$srm_model_samples$cu_target_coeffs[,i], HPDI)
        }
      }

      results_list[[7]] = results_srm_target_cu

    ######### Calculate all cu within effects
     results_srm_within_cu[1,] = sum_stats("Cluster-unit within effects sd", samples$srm_model_samples$cu_focal_target_sd[,3], HPDI)
     if(Q4_cu>0){
     coeff_names = colnames(input$data$cu_within_set)[-1]
        for(i in 1:Q4_cu){
     results_srm_within_cu[1+i,] = sum_stats(paste0("Cluster-unit within effects coeffs, ", coeff_names[i] ), samples$srm_model_samples$cu_within_effects[,i], HPDI)
        }
      }

      results_list[[8]] = results_srm_within_cu

    ######### Calculate all cu between dyad effects
     results_srm_between_cu[1,] = sum_stats("Cluster-unit between effects sd", c(samples$srm_model_samples$cu_dyadic_sd), HPDI)
     if(Q3_cu>0){
     coeff_names = dimnames(input$data$cu_between_set)[[3]][-1]
        for(i in 1:Q3_cu){
     results_srm_between_cu[1+i,] = sum_stats(paste0("Cluster-unit between effects coeffs, ", coeff_names[i] ), samples$srm_model_samples$cu_between_effects[,i], HPDI)
        }
      }
     results_list[[9]] = results_srm_between_cu

     ######### Calculate all other cu effects
     results_srm_base_cu = matrix(NA, nrow=5, ncol=10)
     results_srm_base_cu[1,] = sum_stats("Cluster-unit within offset", samples$srm_model_samples$cu_within_cu_offset, HPDI)
     results_srm_base_cu[2,] = sum_stats("Cluster-unit focal-target effects rho (generalized reciprocity)", samples$srm_model_samples$G_cu_corr[,1,2], HPDI)
     results_srm_base_cu[3,] = sum_stats("Cluster-unit focal-within effects rho", samples$srm_model_samples$G_cu_corr[,1,3], HPDI)
     results_srm_base_cu[4,] = sum_stats("Cluster-unit target-within effects rho", samples$srm_model_samples$G_cu_corr[,2,3], HPDI)
     results_srm_base_cu[5,] = sum_stats("Cluster-unit dyadic effects rho (dyadic reciprocity)", samples$srm_model_samples$cu_dyadic_L[,2,1], HPDI)

     results_list[[10]] = results_srm_base_cu

   ############# Finally, merge all effects into a list
     for(i in 1:10)
     colnames(results_list[[i]]) = c("Variable", "Median", paste("HPDI", (1-HPDI)/2, sep=":"), paste("HPDI", (1+HPDI)/2, sep=":"), "Mean","SD","P","rhat", "ess_bulk","ess_tail") 

     names(results_list) = c("Layer loadings", "Focal effects: Out-degree", "Target effects: In-degree", "Dyadic effects", "Other estimates", 
                             "Cluster-unit Focal effects: Out-degree", "Cluster-unit Target effects: In-degree", "Cluster-unit Within-CU effects", "Cluster-unit Between-CU effects", "Cluster-unit other estimates")
          
   results_out = rbind(results_srm_loadings, results_srm_focal, results_srm_target, results_srm_dyadic, results_srm_base, results_srm_focal_cu, results_srm_target_cu, results_srm_within_cu, results_srm_between_cu, results_srm_base_cu)
   
   df = data.frame(results_out)
   colnames(df) = c("Variable", "Median", paste("HPDI", (1-HPDI)/2, sep=":"), paste("HPDI", (1+HPDI)/2, sep=":"), "Mean","SD","P","rhat", "ess_bulk","ess_tail") 

   res_final = list(summary=df, summary_list=results_list)

  if(include_samples==TRUE){
    res_final$samples=samples
   }

   print(results_list)

    attr(res_final, "class") = "STRAND Results Object"
    return(res_final)
}
