#############################################################################################################
# Multiplex dimension reduction with clustering-unit effects
#############################################################################################################

# Load libraries
 library(STRAND)
 library(igraph)
 library(ggplot2)
 library(GGally)

 set.seed(1)
 V = 2            # One blocking variable
 G = 3            # Three categories in this variable
 N_id = 40        # Number of people
 N_cu = 12        # Number of households

 B1 = matrix(-13, nrow=1, ncol=1)
 B2 = matrix(0, nrow=G, ncol=G)
 diag(B2) = c(1.5, 1, 2)

 B2[1,3] = -1
 B2[3,2] = -0.5

 Intercept = rep("Any", N_id)
 Clan = sample(c("Darmok", "Jalad", "Tanagra"), N_id, replace=TRUE)

 CU = sample(1:N_cu, size=N_id, replace=TRUE)

 dd = data.frame(ID=c(1:N_id),
                 Income=rnorm(N_id, 0,1), 
                 Emeralds=rnorm(N_id, 0,1),
                 Gold=rbinom(N_id, size=15, prob=0.05), 
                 Kindness=rnorm(N_id,0,1),
                 Freckles=rnorm(N_id,0,1),
                 Clan=Clan,
                 CU=CU
                 )

IncomeDifference = KindnessDifference = matrix(NA, nrow=N_id, ncol=N_id)
  for(i in 1:N_id){
    for(j in 1:N_id){
        IncomeDifference[i,j] = abs(dd$Income[i] - dd$Income[j])
        KindnessDifference[i,j] = dd$Kindness[i] - dd$Kindness[j]
    }
 }

 DyadicPreds = array(NA, c(N_id,N_id,2))
 DyadicPreds[,,1] = IncomeDifference
 DyadicPreds[,,2] = KindnessDifference

 cu = data.frame(ID=c(1:N_cu),
                Land=rnorm(N_cu, 0,1), 
                Trees=rbinom(N_cu, size=10, prob=0.05), 
                Wealth=rnorm(N_cu,0,1),
                Location=rnorm(N_cu,0,1)
                )

Distance = WealthDifference = matrix(NA, nrow=N_cu, ncol=N_cu)

 for(i in 1:N_cu){
    for(j in 1:N_cu){
        Distance[i,j] = abs(cu$Location[i] - cu$Location[j])
        WealthDifference[i,j] = cu$Wealth[i] - cu$Wealth[j]
    }
 }

 CUDyadicPreds = array(NA, c(N_cu,N_cu,2))
 CUDyadicPreds[,,1] = Distance
 CUDyadicPreds[,,2] = WealthDifference


  individual_effects=cbind(c(1.7, -1.3), c(-1.1, 1.09), c(1.2, 1.4))
  dyadic_effects=c(1.3, -0.8)
  cu_individual_effects=cbind(c(1.2, -1.3, 1.5),c(1.5, 1.5, 1.5))
  cu_dyadic_effects=c(-1.3, 1.8)
  sr_sigma = c(1.9, 1.8) 
  sr_rho = -0.75
  dr_sigma = 2.2
  dr_rho = 0.7
  cu_sr_sigma = c(1.3, 2.5, 3.7)
  cu_sr_mu = c(0, 0, 4.1)                                                      
  cu_sr_rho = matrix(c(1.00,  0.59,  0.34, 0.59,  1.00, -0.55, 0.34, -0.55,  1.00), nrow = 3, byrow = TRUE)
  cu_dr_sigma = 3.3
  cu_dr_rho = 0.7
 
 G = simulate_sbm_plus_srm_cu_network(
                          N_id = N_id, 
                          N_cu=N_cu, 
                          CU=CU, 
                          B=list(B1=B1, B2=B2), 
                          V=V, 
                          groups=data.frame(Intercept=factor(Intercept), Clan=factor(Clan)),
                          individual_predictor=data.frame(dd$Emeralds, dd$Gold, dd$Freckles), 
                          individual_effects=individual_effects,
                          dyadic_predictor=DyadicPreds, 
                          dyadic_effects=dyadic_effects,
                          cu_individual_predictor=data.frame(cu$Land, cu$Trees), 
                          cu_individual_effects=cu_individual_effects,
                          cu_dyadic_predictor=CUDyadicPreds, 
                          cu_dyadic_effects=cu_dyadic_effects,
                          sr_sigma = sr_sigma, 
                          sr_rho = sr_rho,
                          dr_sigma = dr_sigma, 
                          dr_rho = dr_rho,
                          cu_sr_sigma = cu_sr_sigma,
                          cu_sr_mu = cu_sr_mu,                                                             
                          cu_sr_rho = cu_sr_rho,
                          cu_dr_sigma = cu_dr_sigma, 
                          cu_dr_rho = cu_dr_rho,
                          outcome_mode="bernoulli",
                          link_mode = "logit"
                                )        

image(G$network)

############################################# Simulate multiplex layers from the latent network
M = 4   # Network layers
EE = 10 # Samples per dyad
alpha = matrix(NA, nrow=M, ncol=2)

# Loadings
alpha[1,] = c(-3, 6)    # Feeding
alpha[2,] = c(0, 6)     # Territory
alpha[3,] = c(-7, 8)    # Courtship
alpha[4,] = c(4, -6)    # Attacking

for(m in 1:M){
print(paste(inv_logit(alpha[m,1]), ";", inv_logit(alpha[m,1] + alpha[m,2])))
}

Outcomes = array(0, c(N_id, N_id, M))

for(m in 1:M){
 for(i in 1:N_id){
  for(j in 1:N_id){
     Outcomes[i,j,m] = rbinom(1, size=EE, prob=inv_logit(alpha[m,1] + alpha[m,2]*G$tie_strength[i,j]))  
  } 
 }   
}

Exposure = matrix(EE, nrow=N_id, ncol=N_id)

par(mfrow=c(1,4))
for(m in 1:M) image(Outcomes[,,m]/10)

################################## Fit model
# Outcomes stored as a labeled list
outcome = list(
 Feeding = Outcomes[,,1],    # Note that the network loading on this layer is forced to be positive to set the direction of the latent axis!
 Territory = Outcomes[,,2], 
 Courtship = Outcomes[,,3], 
 Attacking = Outcomes[,,4]
)

# Exposure stored as a labeled list
exposure = list(
 Feeding = Exposure, 
 Territory = Exposure, 
 Courtship = Exposure,
 Attacking = Exposure
)


block_covariates = data.frame(Clan=factor(Clan))
individual_covariates = data.frame(IndID=paste0("Ind_", c(1:N_id)), ClusterID=paste0("Group_", CU), Emeralds = dd$Emeralds, Gold = dd$Gold, Freckles = dd$Freckles)
dyadic_covariates = list(IncomeDifference = IncomeDifference, KindnessDifference = KindnessDifference)
cu_individual_covariates = data.frame(Land = standardize_strand(cu$Land), Trees = cu$Trees)
cu_dyadic_covariates = list(Distance = Distance, WealthDifference = WealthDifference)

rownames(block_covariates) = rownames(individual_covariates) = individual_covariates$IndID

for(s in 1:2){
  colnames(dyadic_covariates[[s]]) = rownames(dyadic_covariates[[s]]) = individual_covariates$IndID
}

rownames(cu_individual_covariates) = paste0("Group_", c(1:N_cu))

for(s in 1:2){
  colnames(cu_dyadic_covariates[[s]]) = rownames(cu_dyadic_covariates[[s]]) = paste0("Group_", c(1:N_cu))
}

for(m in 1:M){
rownames(outcome[[m]]) = colnames(outcome[[m]]) = individual_covariates$IndID
rownames(exposure[[m]]) = colnames(exposure[[m]]) = individual_covariates$IndID
}

# Merge data
dat = make_strand_data(outcome = outcome,
                       exposure = exposure,
                       cu_ID = "ClusterID",
                       block_covariates = block_covariates, 
                       individual_covariates = individual_covariates, 
                       dyadic_covariates = dyadic_covariates,
                       cu_individual_covariates = cu_individual_covariates, 
                       cu_dyadic_covariates = cu_dyadic_covariates,
                       outcome_mode="binomial",
                       link_mode="logit",
                       multiplex = TRUE
                        )


# Model 
fit_np = fit_multiplex_model_dimension_reduction_cu(
 data=dat,
 block_regression = ~ Clan,
 focal_regression = ~ Emeralds + Gold + Freckles,
 target_regression = ~ Emeralds + Gold + Freckles,
 dyad_regression = ~ IncomeDifference + KindnessDifference,
 cu_focal_regression = ~ Land + Trees,
 cu_target_regression = ~ Land + Trees,
 cu_within_regression = ~ Land + Trees,
 cu_between_regression = ~ Distance + WealthDifference,
 mode="numpyro",
 return_predicted_network = TRUE,
 expected_ties = 200,
 penalty = 1.5,
 prior_loadings = c(1,1,1,-1), 
 stop_reflection_invariance = TRUE,
 mcmc_parameters = list(
   chains = 1, 
   parallel_chains = 1, 
   refresh = 1, 
   iter_warmup = 500, 
   iter_sampling = 500,
   init=0, 
   max_treedepth = 12, 
   adapt_delta = 0.98)
)

# Check fit and loadings
res_np = summarize_strand_results(fit_np)

# Model 
fit_stan = fit_multiplex_model_dimension_reduction_cu(
 data=dat,
 block_regression = ~ Clan,
 focal_regression = ~ Emeralds + Gold + Freckles,
 target_regression = ~ Emeralds + Gold + Freckles,
 dyad_regression = ~ IncomeDifference + KindnessDifference,
 cu_focal_regression = ~ Land + Trees,
 cu_target_regression = ~ Land + Trees,
 cu_within_regression = ~ Land + Trees,
 cu_between_regression = ~ Distance + WealthDifference,
 mode="mcmc",
 return_predicted_network = TRUE,
 expected_ties = 250,
 penalty = 2.5,
 prior_loadings = c(1,1,1,-1), 
 stop_reflection_invariance = TRUE,
 mcmc_parameters = list(
   chains = 1, 
   parallel_chains = 1, 
   refresh = 1, 
   iter_warmup = 500, 
   iter_sampling = 500,
   init=0, 
   max_treedepth = 12, 
   adapt_delta = 0.98)
)

# Check fit and loadings
res_stan = summarize_strand_results(fit_stan)

##########################################
# Check latent network recovery
par(mfrow=c(2,3))
image(apply(res_np$samples$predicted_network_sample, 2:3, mean))
image(G$tie_strength)
plot(c(apply(res_np$samples$predicted_network_sample, 2:3, mean)), c(G$tie_strength))

image(apply(res_stan$samples$predicted_network_sample, 2:3, mean))
image(G$tie_strength)
plot(c(apply(res_stan$samples$predicted_network_sample, 2:3, mean)), c(G$tie_strength))




make_plot = function(X){
  df = X$summary

colnames(df) = c("Variable",  "Median",  "L",  "H",    "Mean",    "SD", "P", "rhat", "ess_bulk", "ess_tail")

df$Type = c("Loading", "Loading", "Loading", "Loading", 
            "Loading", "Loading", "Loading", "Loading",
            "Loading", "Loading", "Loading", "Loading",
            "SD", "Slope","Slope", "Slope",
            "SD", "Slope","Slope", "Slope",
            "SD", "Slope", "Slope", "Other", "Other", 
            "Offset", "Offset", "Offset", "Offset","Offset", "Offset", "Offset", "Offset","Offset", "Offset",
            "SD","Slope", "Slope",
            "SD", "Slope","Slope", 
            "SD","Slope", "Slope",
            "SD","Slope", "Slope",
            "Other",
            "Other","Other","Other","Other")


df$Category = c("Loading", "Loading", "Loading", "Loading", 
                "Loading", "Loading", "Loading", "Loading",
                "Loading", "Loading", "Loading", "Loading",
                "Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Individual-level", "Individual-level", "Individual-level", "Individual-level",
                "Individual-level", "Individual-level", "Individual-level", "Individual-level", "Individual-level", 
                "Individual-level", "Individual-level", "Individual-level", "Individual-level","Individual-level", "Individual-level", "Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Cluster-level","Cluster-level", "Cluster-level",
                "Cluster-level", "Cluster-level","Cluster-level", 
                "Cluster-level","Cluster-level", "Cluster-level",
                "Cluster-level","Cluster-level", "Cluster-level",
                "Cluster-level","Cluster-level","Cluster-level","Cluster-level","Cluster-level")

df$Category2 = c("Loading", "Loading", "Loading", "Loading", 
                 "Loading", "Loading", "Loading", "Loading",
                 "Loading", "Loading", "Loading", "Loading",
                 "SD", "Sender","Sender", "Sender",
                 "SD", "Receiver","Receiver", "Receiver",
                 "SD", "Dyadic", "Dyadic", "Rho", "Rho", 
                 "Block", "Block", "Block", "Block","Block", "Block", "Block", "Block","Block", "Block",
                 "SD", "Sender", "Sender",
                 "SD", "Receiver","Receiver", 
                 "SD","Within", "Within",
                 "SD","Between", "Between",
                 "Within",
                 "Rho","Rho","Rho","Rho")

Offset = 5.4   # The data had no intercept parameter, but the model does, so we have to shift these data points

df$True = c(alpha[,1], alpha[,2], NA, NA, NA, NA, sr_sigma[1], individual_effects[1,],
            sr_sigma[2], individual_effects[2,],
            dr_sigma, dyadic_effects, sr_rho, dr_rho, 
            Offset-Offset, B2[1,]-Offset, B2[2,]-Offset, B2[3,]-Offset,
            cu_sr_sigma[1], cu_individual_effects[1,],
            cu_sr_sigma[2], cu_individual_effects[2,], 
            cu_sr_sigma[3], cu_individual_effects[3,],
            cu_dr_sigma, cu_dyadic_effects,
            cu_sr_mu[3],
            cu_sr_rho[1,2],cu_sr_rho[1,3],cu_sr_rho[2,3],cu_dr_rho)


df$Median = as.numeric(as.character(df$Median))
df$L = as.numeric(as.character(df$L))
df$H = as.numeric(as.character(df$H))

df = df[which(df$Variable != "offset, Any to Any"),]

return(df)
}

df_np = make_plot(res_np)
df_np$Engine = "NumPyro"

df_stan = make_plot(res_stan)
df_stan$Engine = "Stan"

df = rbind(df_stan, df_np)

testfit = ggplot(df, aes(x=Variable,y=Median,ymin=L,ymax=H, group=Engine, color=Engine))+ 
     geom_linerange(size=1.25, position = position_dodge(width = 0.5))+
     geom_point(size=2, position = position_dodge(width = 0.5))+
     geom_point(aes(x=Variable,y=True),size=2, position = position_dodge(width = 0.5), color="darkred")+
     geom_hline(aes(yintercept=0),color="black",linetype="dashed")+coord_flip() + facet_grid(Category+Category2 ~ . , scales ="free", space="free") +
     labs(x="Variable", y="Value") + theme(strip.text.x = element_text(size=12,face="bold"), 
     strip.text.y = element_text(size=12,face="bold"),axis.text=element_text(size=12),axis.title=element_text(size=14,
     face="bold"))+theme(strip.text.y = element_text(angle = 360)) +  theme(panel.spacing = unit(1, "lines")) +
      scale_color_manual(
      values = c("#E28B3E","#5DA2A0","#DF6866","#195A41")
     ) +  theme(legend.text=element_text(size=12)) 
testfit

