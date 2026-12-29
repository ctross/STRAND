functions{
    //# probability of observed variables relevant to ij dyad
    real prob_sgij(array[] int sij, array[] int sji, int tie, vector fpri, vector fprj, vector rtti, vector rttj, real theta) {
       vector[2] y;
      
    //# model likelihood
    if(tie==0){
            //# prob i says i helps j
        y[1] = bernoulli_logit_lpmf(sij[1] | fpri[1]);

            //# prob j says i helps j
            if(sji[1] == 0){
        y[2] = bernoulli_logit_lpmf(sji[2] | fprj[2]);
                           }
              else{
        y[2] = log_mix(theta, 
                      bernoulli_logit_lpmf(sji[2] | 1),
                      bernoulli_logit_lpmf(sji[2] | fprj[2])); 
                           }
      }

    else{ //#  if(tie==1){
        //# prob i says i helps j
        y[1] = bernoulli_logit_lpmf(sij[1] | rtti[1]);

        //# prob j says i helps j
        if(sji[1] == 0){
        y[2] = bernoulli_logit_lpmf(sji[2] | rttj[2]);
                      }
              else{
        y[2] = log_mix(theta, 
                      bernoulli_logit_lpmf(sji[2] | 1),
                      bernoulli_logit_lpmf(sji[2] | rttj[2])); 
        }
      }
        return(sum(y));
    }
}

data{                                                                                                       
  //# Array dimension variables                                   
    int N_id;                                  //# Number of people                                                                                                   
    int N_responses;                           //# Number of outcome networks
    array[6] int N_params;                     //# Number of focal, target, and dyadic predictors
    int N_networktypes;   

  //# Block predictor variables 
    int N_group_vars;                                //# Number of block structure variables
    int max_N_groups;                                //# Max number of group labels in any variable
    array[N_group_vars] int N_groups_per_var;        //# Number of group labels, per variable type
    array[N_id, N_group_vars] int block_set;         //# Dataframe holding the group ID codes for each person (rows) for each variable type (cols)

  //# Focal, target, and dyadic predictor variables                                                                                                      
    matrix[N_id, N_params[1]] focal_set;       //# Focal slash decider predictor variables    
    matrix[N_id, N_params[2]] target_set;      //# Target slash alter predictor variables
    matrix[N_id, N_params[3]] fpr_set;         //# False postive rate predictors
    matrix[N_id, N_params[4]] rtt_set;         //# Recall rate of true ties predictors
    matrix[N_id, N_params[5]] theta_set;       //# Question duplication bias preditors

    array[N_id, N_id, N_params[6]] real dyad_set;    //# Dyadic predictor variables

  //# Outcome and exposure data
    array[N_id,N_id,N_responses] int outcomes;       //# Outcome network of binary ties
    array[N_id,N_id,N_responses] int mask;           //# Mask for each outcome

    int N_missing_focal_set;  
    int N_missing_target_set;  
    int N_missing_dyad_set;  
    int N_missing_fpr_set;
    int N_missing_rtt_set;
    int N_missing_theta_set;

    array[N_missing_focal_set,2] int locations_missing_focal_set;  
    array[N_missing_target_set,2] int locations_missing_target_set;  
    array[N_missing_dyad_set,3] int locations_missing_dyad_set;  
    array[N_missing_fpr_set,2] int locations_missing_fpr_set;  
    array[N_missing_rtt_set,2] int locations_missing_rtt_set;  
    array[N_missing_theta_set,2] int locations_missing_theta_set;  

    matrix[2, N_params[1]-1] focal_lims;  
    matrix[2, N_params[2]-1] target_lims;  
    matrix[2, N_params[3]-1] fpr_lims;
    matrix[2, N_params[4]-1] rtt_lims; 
    matrix[2, N_params[5]-1] theta_lims;
    matrix[2, N_params[6]-1] dyad_lims;

  //# Accessory paramters 
    matrix[23, 2] priors;                      //# Priors in a matrix, see details in the make_priors() function
    int export_network;                        //# Controls export of predictions
    int stop_reflection_invariance;            //# Boolean to turn on penalty
    real penalty_raw;                          //# penalty term on sparsity
}

transformed data{
 real S;
 real penalty;

 matrix[N_id, N_params[1]-1] focal_predictors; 
 matrix[N_id, N_params[2]-1] target_predictors; 
 matrix[N_id, N_params[3]-1] fpr_predictors; 
 matrix[N_id, N_params[4]-1] rtt_predictors; 
 matrix[N_id, N_params[5]-1] theta_predictors; 

 array[N_id, N_id, N_params[6]-1] real dyad_predictors;

 //# Store some key indexes
    array[max_N_groups, N_group_vars] int N_per_group;      //# Number of people in each block-type for each group variable
    array[N_group_vars+1] int block_indexes;                //# The indexes of each block parameter when stored as a vector instead of ragged array
    int block_param_size;                                   //# Total number of block-level parameters

 //# Get size of parameters for block model
    block_param_size = 0;                             //# Start at zero
    block_indexes[1] = 0;                             //# Start at zero for first index 
    
    for(q in 1: N_group_vars){
     block_param_size += N_groups_per_var[q]*N_groups_per_var[q];                      //# Count up number of parameters in each K by K block matrix and add to total
     block_indexes[1+q] = N_groups_per_var[q]*N_groups_per_var[q] + block_indexes[q];  //# Create cummulative sum of block indices, by adding new sum to old sum
     }

 //# First fill with scrap
    for(q in 1: N_group_vars){
    for(k in 1: max_N_groups){
     N_per_group[k, q] = 0;   
     }}

 //# Now fill in real values
    for(q in 1: N_group_vars){
    for(i in 1:N_id){
     N_per_group[block_set[i,q],q] += 1;
     }}

 //# Make penalty terms
   S = 0;
   for(i in 1:N_id){
   for(j in 1:N_id){
     if(i != j){
      if(mask[i,j,1]==0){
       S += (outcomes[i,j,1] + outcomes[j,i,2])/2.0;
      }
     }
   }}

   penalty = S^(1/penalty_raw);

 //# Make pruned data
  if(N_params[1]>1){
  for(i in 2:N_params[1]){
  focal_predictors[ , i-1] = focal_set[,i];  
   }}

  if(N_params[2]>1){
  for(i in 2:N_params[2]){
  target_predictors[ , i-1] = target_set[,i];  
   }}

  if(N_params[3]>1){
  for(i in 2:N_params[3]){
  fpr_predictors[ , i-1] = fpr_set[,i];  
   }}

  if(N_params[4]>1){
  for(i in 2:N_params[4]){
  rtt_predictors[ , i-1] = rtt_set[,i];  
   }}

  if(N_params[5]>1){
  for(i in 2:N_params[5]){
  theta_predictors[ , i-1] = theta_set[,i];  
   }}

  if(N_params[6]>1){
  for(i in 2:N_params[6]){
  dyad_predictors[ , , i-1] = dyad_set[,,i];  
   }}

  //# Missing data parameter limits
    vector[N_missing_focal_set] imp_focal_set_L;  
    vector[N_missing_target_set] imp_target_set_L;  
    vector[N_missing_dyad_set] imp_dyad_set_L;  
    vector[N_missing_fpr_set] imp_fpr_set_L;  
    vector[N_missing_rtt_set] imp_rtt_set_L;
    vector[N_missing_theta_set] imp_theta_set_L;    

    vector[N_missing_focal_set] imp_focal_set_H;  
    vector[N_missing_target_set] imp_target_set_H;  
    vector[N_missing_dyad_set] imp_dyad_set_H;  
    vector[N_missing_fpr_set] imp_fpr_set_H;  
    vector[N_missing_rtt_set] imp_rtt_set_H;
    vector[N_missing_theta_set] imp_theta_set_H;  

    //# Now map in missings
    for(q in 1:N_missing_focal_set){
     imp_focal_set_L[q] = focal_lims[1, locations_missing_focal_set[q, 2] - 1];
     imp_focal_set_H[q] = focal_lims[2, locations_missing_focal_set[q, 2] - 1];
    }

    for(q in 1:N_missing_target_set){
     imp_target_set_L[q] = target_lims[1, locations_missing_target_set[q, 2] - 1];
     imp_target_set_H[q] = target_lims[2, locations_missing_target_set[q, 2] - 1];
    }

    for(q in 1:N_missing_dyad_set){
     imp_dyad_set_L[q] = dyad_lims[1, locations_missing_dyad_set[q, 3] - 1];
     imp_dyad_set_H[q] = dyad_lims[2, locations_missing_dyad_set[q, 3] - 1];
    }

    for(q in 1:N_missing_fpr_set){
     imp_fpr_set_L[q] = fpr_lims[1, locations_missing_fpr_set[q, 2] - 1];
     imp_fpr_set_H[q] = fpr_lims[2, locations_missing_fpr_set[q, 2] - 1];
    }

    for(q in 1:N_missing_rtt_set){
     imp_rtt_set_L[q] = rtt_lims[1, locations_missing_rtt_set[q, 2] - 1];
     imp_rtt_set_H[q] = rtt_lims[2, locations_missing_rtt_set[q, 2] - 1];
    }

    for(q in 1:N_missing_theta_set){
     imp_theta_set_L[q] = theta_lims[1, locations_missing_theta_set[q, 2] - 1];
     imp_theta_set_H[q] = theta_lims[2, locations_missing_theta_set[q, 2] - 1];
    }
}

parameters{
    //######################################################## Observation model
    //# Measurement model
    vector[N_networktypes] false_positive_rate;
    vector[N_networktypes] recall_of_true_ties;
    real theta_mean;

    vector<lower=0>[N_networktypes] fpr_sigma;
    vector<lower=0>[N_networktypes] rtt_sigma;
    real<lower=0> theta_sigma;

    array[N_id] vector[N_networktypes] fpr_raw;
    array[N_id] vector[N_networktypes] rtt_raw;
    array[N_id] real theta_raw;

    array[N_networktypes] vector[N_params[3]-1] fpr_effects;
    array[N_networktypes] vector[N_params[4]-1] rtt_effects; 
    vector[N_params[5]-1] theta_effects;   

    //########################################################### Latent Network
    //# Block effects, stored as a vector to save space
    vector[block_param_size] block_effects;

    vector<lower=0>[2] sr_sigma;  //# Variation of sender-receiver effects
    cholesky_factor_corr[2] sr_L;
    array[N_id] vector[2] sr_raw;

    real<lower=0> dr_sigma;     //# Variation of dyadic effects
    cholesky_factor_corr[2] dr_L;
    matrix[N_id, N_id] dr_raw;

    //# Effects of covariate
    vector[N_params[1]-1] focal_effects;
    vector[N_params[2]-1] target_effects;
    vector[N_params[6]-1] dyad_effects; 

    //# Missing data parameters
    vector<lower=0, upper=1>[N_missing_focal_set] imp_focal_set;  
    vector<lower=0, upper=1>[N_missing_target_set] imp_target_set;  
    vector<lower=0, upper=1>[N_missing_dyad_set] imp_dyad_set;  
    vector<lower=0, upper=1>[N_missing_fpr_set] imp_fpr_set;  
    vector<lower=0, upper=1>[N_missing_rtt_set] imp_rtt_set;
    vector<lower=0, upper=1>[N_missing_theta_set] imp_theta_set;    
}

transformed parameters{
    matrix[2, 2] G_corr; 
    matrix[2, 2] D_corr; 

    G_corr = tcrossprod(sr_L); 
    D_corr = tcrossprod(dr_L);  
}

model{
  array[N_id] vector[2] sr;
  matrix[N_id, N_id] dr;
  array[N_id] vector[N_networktypes] fpr;
  array[N_id] vector[N_networktypes] rtt;
  array[N_id] real theta;

  vector[2] scrap;

  matrix[N_id, N_id] p;
  matrix[N_id, N_id] mixed_p;

  array[N_group_vars] matrix[max_N_groups, max_N_groups] B;  //# Block effects, in array form
  vector[N_group_vars] br;                                   //# Sum of block effects per dyad 

  matrix[N_id, N_params[1]-1] focal_predictors_mixed = focal_predictors;
  matrix[N_id, N_params[2]-1] target_predictors_mixed = target_predictors;
  matrix[N_id, N_params[3]-1] fpr_predictors_mixed = fpr_predictors;
  matrix[N_id, N_params[4]-1] rtt_predictors_mixed = rtt_predictors;
  matrix[N_id, N_params[5]-1] theta_predictors_mixed = theta_predictors;
  array[N_id, N_id, N_params[6]-1] real dyad_predictors_mixed = dyad_predictors;

    //# Priors on imputed values
     imp_focal_set ~ uniform(0, 1);  
     imp_target_set ~ uniform(0, 1);   
     imp_dyad_set ~ uniform(0, 1);
     imp_fpr_set ~ uniform(0, 1);   
     imp_rtt_set ~ uniform(0, 1); 
     imp_theta_set ~ uniform(0, 1); 

    //# Now map in missings
    for(q in 1:N_missing_focal_set){
     focal_predictors_mixed[locations_missing_focal_set[q,1], locations_missing_focal_set[q,2]-1] = imp_focal_set_L[q] + (imp_focal_set_H[q] - imp_focal_set_L[q]) * imp_focal_set[q];
    }
    
    for(q in 1:N_missing_target_set){
     target_predictors_mixed[locations_missing_target_set[q,1], locations_missing_target_set[q,2]-1] = imp_target_set_L[q] + (imp_target_set_H[q] - imp_target_set_L[q]) * imp_target_set[q];
    }

    for(q in 1:N_missing_dyad_set){
     dyad_predictors_mixed[locations_missing_dyad_set[q,1], locations_missing_dyad_set[q,2], locations_missing_dyad_set[q,3]-1] = imp_dyad_set_L[q] + (imp_dyad_set_H[q] - imp_dyad_set_L[q]) * imp_dyad_set[q];
    }

    for(q in 1:N_missing_fpr_set){
     fpr_predictors_mixed[locations_missing_fpr_set[q,1], locations_missing_fpr_set[q,2]-1] = imp_fpr_set_L[q] + (imp_fpr_set_H[q] - imp_fpr_set_L[q]) * imp_fpr_set[q];
    }

    for(q in 1:N_missing_rtt_set){
     rtt_predictors_mixed[locations_missing_rtt_set[q,1], locations_missing_rtt_set[q,2]-1] = imp_rtt_set_L[q] + (imp_rtt_set_H[q] - imp_rtt_set_L[q]) * imp_rtt_set[q];
    }

    for(q in 1:N_missing_theta_set){
     theta_predictors_mixed[locations_missing_theta_set[q,1], locations_missing_theta_set[q,2]-1] = imp_theta_set_L[q] + (imp_theta_set_H[q] - imp_theta_set_L[q]) * imp_theta_set[q];
    }

    //# Priors on effects of covariates
     focal_effects ~ normal(priors[12,1], priors[12,2]);
     target_effects ~ normal(priors[13,1], priors[13,2]);
     dyad_effects ~ normal(priors[14,1], priors[14,2]);
     theta_effects ~ normal(priors[9,1], priors[9,2]);

   for(k in 1:N_networktypes){
    fpr_effects[k] ~ normal(priors[7,1], priors[7,2]);
    rtt_effects[k] ~ normal(priors[8,1], priors[8,2]); 
    }
    
    //# Priors for measurement model
    false_positive_rate ~ normal(priors[1,1], priors[1,2]);
    recall_of_true_ties ~ normal(priors[2,1], priors[2,2]);
    theta_mean ~ normal(priors[3,1], priors[3,2]);

    fpr_sigma ~ exponential(priors[4,1]);
    rtt_sigma ~ exponential(priors[5,1]);
    theta_sigma ~ exponential(priors[6,1]);

    for(i in 1:N_id){
    fpr_raw[i] ~ normal(0,1);
    rtt_raw[i] ~ normal(0,1);
    theta_raw[i] ~ normal(0,1);
    }

    for(i in 1:N_id){
    vector[N_networktypes] fpr_terms;
    vector[N_networktypes] rtt_terms;

     for(k in 1:N_networktypes){
      fpr_terms[k] = dot_product(fpr_effects[k],  to_vector(fpr_predictors_mixed[i])); 
      rtt_terms[k] = dot_product(rtt_effects[k],  to_vector(rtt_predictors_mixed[i])); 
     }

    fpr[i] = false_positive_rate + fpr_sigma .* fpr_raw[i] + fpr_terms;
    rtt[i] = recall_of_true_ties + rtt_sigma .* rtt_raw[i] + rtt_terms;
    theta[i] = inv_logit(theta_mean + theta_sigma * theta_raw[i] + dot_product(theta_effects,  to_vector(theta_predictors_mixed[i])));
    }    

    //# Sender-receiver priors for social relations model
    for(i in 1:N_id)
    sr_raw[i] ~ normal(0,1);

    sr_sigma ~ normal(priors[15,1], priors[15,2]);
    sr_L ~ lkj_corr_cholesky(priors[17,1]);

    for(i in 1:N_id){
     vector[2] sr_terms;

     sr_terms[1] = dot_product(focal_effects,  to_vector(focal_predictors_mixed[i]));
     sr_terms[2] = dot_product(target_effects,  to_vector(target_predictors_mixed[i]));  

     sr[i] = diag_pre_multiply(sr_sigma, sr_L) * sr_raw[i] + sr_terms;
     }

    //# Dyadic priors for social relations model
    to_vector(dr_raw) ~ normal(0,1);
    dr_sigma ~ normal(priors[16,1], priors[16,2]);
    dr_L ~ lkj_corr_cholesky(priors[18,1]);

    for(i in 1:(N_id-1)){
    for(j in (i+1):N_id){
     scrap[1] = dr_raw[i,j];
     scrap[2] = dr_raw[j,i];
     scrap = rep_vector(dr_sigma, 2) .* (dr_L*scrap);
     dr[i,j] = scrap[1] + dot_product(dyad_effects,  to_vector(dyad_predictors_mixed[i, j, ]));
     dr[j,i] = scrap[2] + dot_product(dyad_effects,  to_vector(dyad_predictors_mixed[j, i, ]));
     }}

    for(i in 1:N_id){
     dr[i,i] = -99; //# ignore this :)
    }

    //# The first step, is to transform the vector of block effects into a list of matrices
    for(q in 1:N_group_vars){
      B[q,1:N_groups_per_var[q], 1:N_groups_per_var[q]] = to_matrix(block_effects[(block_indexes[q]+1):(block_indexes[q+1])], N_groups_per_var[q], N_groups_per_var[q]);
    }

    //# Then put priors on B, which scale loosely with the block size
    for ( q in 1:N_group_vars ){
    for ( i in 1:N_groups_per_var[q] ){
        for ( j in 1:N_groups_per_var[q] ) {
            if ( i==j ) {
                B[q,i,j] ~ normal(logit(priors[10,1]/sqrt(N_per_group[i,q])), priors[10,2]);   //# transfers more likely within groups
            } else {
                B[q,i,j] ~ normal(logit(priors[11,1]/sqrt(N_per_group[i,q]*0.5 + N_per_group[j,q]*0.5)), priors[11,2]); //# transfers less likely between groups
            }
        }}
    }

    //# likelihood
    for ( i in 1:N_id ) {
        for ( j in 1:N_id ) {
            if ( i != j ) {
              if(mask[i,j,1]==0){
                vector[2] terms;

                //# consider each possible state of true tie and compute prob of data
                for(tie in 0:1) {
                  terms[tie+1] = prob_sgij(outcomes[i,j,], outcomes[j,i,], tie, fpr[i], fpr[j], rtt[i], rtt[j], theta[j]);
                }

                for(q in 1:N_group_vars){
                 br[q] = B[q,block_set[i,q], block_set[j,q]]; //# Extract all of the block components for this dyad
                 }
                
      p[i,j] = inv_logit( sum(br) + sr[i,1] + sr[j,2] + dr[i,j] );  //# Model as a mixture distribution
      mixed_p[i,j] = log_mix( p[i,j] , terms[2] , terms[1] );       //# Model as a mixture distribution
      } else{
        p[i,j] = inv_logit( sum(br) + sr[i,1] + sr[j,2] + dr[i,j] );  
        mixed_p[i,j] = 0;                                             //# If censored, cut out of sum                         
      }
   }
  }}

  for ( i in 1:N_id ) {
   p[i,i] = 0; //# we only defined the off diagonal above. here we set the diagonal to zero, in order to call sum below
   mixed_p[i,i] = 0;
   }

 target += sum(mixed_p);
 
 if(stop_reflection_invariance==1){
  target += normal_lpdf(sum(p) | S, penalty); //# Stop label switching by penalizing the distance between report density and outcome density
  }
 }

generated quantities{
    //# compute posterior prob of each network tie
    matrix[N_id*export_network, N_id*export_network] p_tie_out;
    array[N_id*export_network] vector[N_networktypes*export_network] fpr;
    array[N_id*export_network] vector[N_networktypes*export_network] rtt;
    array[N_id*export_network] vector[2*export_network] sr;
    matrix[N_id*export_network, N_id*export_network] dr;
    array[N_id*export_network] real theta;
 
    if(export_network==1){                
                vector[2] terms;
                int tie;
                vector[2] scrap;
                matrix[N_id, N_id] p;
                array[N_group_vars] matrix[max_N_groups, max_N_groups] B;

    matrix[N_id, N_params[1]-1] focal_predictors_mixed = focal_predictors;
    matrix[N_id, N_params[2]-1] target_predictors_mixed = target_predictors;
    matrix[N_id, N_params[3]-1] fpr_predictors_mixed = fpr_predictors;
    matrix[N_id, N_params[4]-1] rtt_predictors_mixed = rtt_predictors;
    matrix[N_id, N_params[5]-1] theta_predictors_mixed = theta_predictors;
    array[N_id, N_id, N_params[6]-1] real dyad_predictors_mixed = dyad_predictors;


    //# Now map in missings
    for(q in 1:N_missing_focal_set){
     focal_predictors_mixed[locations_missing_focal_set[q,1], locations_missing_focal_set[q,2]-1] = imp_focal_set_L[q] + (imp_focal_set_H[q] - imp_focal_set_L[q]) * imp_focal_set[q];
    }
    
    for(q in 1:N_missing_target_set){
     target_predictors_mixed[locations_missing_target_set[q,1], locations_missing_target_set[q,2]-1] = imp_target_set_L[q] + (imp_target_set_H[q] - imp_target_set_L[q]) * imp_target_set[q];
    }

    for(q in 1:N_missing_dyad_set){
     dyad_predictors_mixed[locations_missing_dyad_set[q,1], locations_missing_dyad_set[q,2], locations_missing_dyad_set[q,3]-1] = imp_dyad_set_L[q] + (imp_dyad_set_H[q] - imp_dyad_set_L[q]) * imp_dyad_set[q];
    }

    for(q in 1:N_missing_fpr_set){
     fpr_predictors_mixed[locations_missing_fpr_set[q,1], locations_missing_fpr_set[q,2]-1] = imp_fpr_set_L[q] + (imp_fpr_set_H[q] - imp_fpr_set_L[q]) * imp_fpr_set[q];
    }

    for(q in 1:N_missing_rtt_set){
     rtt_predictors_mixed[locations_missing_rtt_set[q,1], locations_missing_rtt_set[q,2]-1] = imp_rtt_set_L[q] + (imp_rtt_set_H[q] - imp_rtt_set_L[q]) * imp_rtt_set[q];
    }

    for(q in 1:N_missing_theta_set){
     theta_predictors_mixed[locations_missing_theta_set[q,1], locations_missing_theta_set[q,2]-1] = imp_theta_set_L[q] + (imp_theta_set_H[q] - imp_theta_set_L[q]) * imp_theta_set[q];
    }


    for(i in 1:N_group_vars){
     B[i,1:N_groups_per_var[i], 1:N_groups_per_var[i]] = to_matrix(block_effects[(block_indexes[i]+1):(block_indexes[i+1])], N_groups_per_var[i], N_groups_per_var[i]);
    }
           
            
    for(i in 1:N_id){
     vector[2] sr_terms;

     sr_terms[1] = dot_product(focal_effects,  to_vector(focal_predictors_mixed[i]));
     sr_terms[2] = dot_product(target_effects,  to_vector(target_predictors_mixed[i]));  

     sr[i] = diag_pre_multiply(sr_sigma, sr_L) * sr_raw[i] + sr_terms;
     }

    for(i in 1:(N_id-1)){
    for(j in (i+1):N_id){
      vector[N_group_vars] br1;
      vector[N_group_vars] br2;

     scrap[1] = dr_raw[i,j];
     scrap[2] = dr_raw[j,i];
     scrap = rep_vector(dr_sigma, 2) .* (dr_L*scrap);

    for(q in 1:N_group_vars){
        br1[q] = B[q,block_set[i,q], block_set[j,q]];
        br2[q] = B[q,block_set[j,q], block_set[i,q]];
         }

     dr[i,j] = scrap[1] + dot_product(dyad_effects,  to_vector(dyad_predictors_mixed[i, j, ])) + sum(br1);
     dr[j,i] = scrap[2] + dot_product(dyad_effects,  to_vector(dyad_predictors_mixed[j, i, ])) + sum(br2);
    }}

    for(i in 1:N_id){
     dr[i,i] = -99; //# ignore this :)
    }

    for(i in 1:N_id){
    vector[N_networktypes] fpr_terms;
    vector[N_networktypes] rtt_terms;

     for(k in 1:N_networktypes){
      fpr_terms[k] = dot_product(fpr_effects[k],  to_vector(fpr_predictors_mixed[i])); 
      rtt_terms[k] = dot_product(rtt_effects[k],  to_vector(rtt_predictors_mixed[i])); 
     }

    fpr[i] = false_positive_rate + fpr_sigma .* fpr_raw[i] + fpr_terms;
    rtt[i] = recall_of_true_ties + rtt_sigma .* rtt_raw[i] + rtt_terms;
    theta[i] = inv_logit(theta_mean + theta_sigma * theta_raw[i] + dot_product(theta_effects,  to_vector(theta_predictors_mixed[i])));
    }  

    for ( i in 1:N_id ) {
        for ( j in 1:N_id ) {
            if ( i != j ) {
              if(mask[i,j,1]==0){
                // # consider each possible state of true tie and compute prob of data
                p[i,j] = inv_logit( sr[i,1] + sr[j,2] + dr[i,j]);

                tie = 0;
                terms[1] = 
                    log1m( p[i,j] ) + 
                    prob_sgij(outcomes[i,j,], outcomes[j,i,], tie, fpr[i], fpr[j], rtt[i], rtt[j], theta[j]);

                tie = 1;
                terms[2] = 
                    log( p[i,j] ) + 
                    prob_sgij(outcomes[i,j,], outcomes[j,i,], tie, fpr[i], fpr[j], rtt[i], rtt[j], theta[j]);

                p_tie_out[i,j] = exp(terms[2] - log_sum_exp( terms ));
                } else{
                  p[i,j] = inv_logit( sr[i,1] + sr[j,2] + dr[i,j]);
                  p_tie_out[i,j] = p[i,j];                                  //# If no data, best guess is p[i,j]
                }
            }
        }//j
    }//i

  for ( i in 1:N_id ) {
   p[i,i] = 0; 
   p_tie_out[i,i] = 0;
   }
 }
}



