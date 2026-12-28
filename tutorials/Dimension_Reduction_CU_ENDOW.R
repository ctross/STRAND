#############################################################################################################
# Multiplex dimension reduction with clustering-unit effects
#############################################################################################################

# Load libraries
 library(STRAND)
 library(igraph)
 library(ggplot2)

 set.seed(1)

# Extract data
 data(ENDOW_Data)
 outcome = ENDOW_Data$outcome
 block_covariates = ENDOW_Data$block_covariates
 individual_covariates = ENDOW_Data$individual_covariates
 dyadic_covariates = ENDOW_Data$dyadic_covariates
 cu_individual_covariates = ENDOW_Data$cu_individual_covariates
 cu_dyadic_covariates = ENDOW_Data$cu_dyadic_covariates
 
# Organize data
individual_covariates$Age = standardize_strand(individual_covariates$Age)
individual_covariates$Education = standardize_strand(individual_covariates$Education)

dyadic_covariates$Relatedness = standardize_strand(dyadic_covariates$Relatedness)

cu_individual_covariates$GoodsValues = log(cu_individual_covariates$GoodsValues + 500) 
cu_individual_covariates$IncomeMonthly = log(cu_individual_covariates$IncomeMonthly + 50) 

cu_dyadic_covariates = list(Distance = cu_dyadic_covariates$Distance)

dat = make_strand_data(outcome = outcome,
                       cu_ID = "HHID",
                       block_covariates = block_covariates, 
                       individual_covariates = individual_covariates, 
                       dyadic_covariates = dyadic_covariates,
                       cu_individual_covariates = cu_individual_covariates, 
                       cu_dyadic_covariates = cu_dyadic_covariates,
                       outcome_mode="bernoulli",
                       link_mode="logit",
                       multiplex = TRUE,
                       check_standardization = FALSE
                        )

# Model 
fit_np = fit_multiplex_model_dimension_reduction_cu(
 data=dat,
 block_regression = ~ Ethnicity + Sex,
 focal_regression = ~ Age + Religion + Education,
 target_regression = ~ Age + Religion + Education,
 dyad_regression = ~  Friendship + Work + Relatedness + Spouses,
 cu_focal_regression = ~ GoodsValues + IncomeMonthly + Size,
 cu_target_regression = ~ GoodsValues + IncomeMonthly + Size,
 cu_within_regression = ~ GoodsValues + IncomeMonthly + Size,
 cu_between_regression = ~ Distance,
 mode="numpyro",
 return_predicted_network = TRUE,
 expected_ties = 300,
 penalty = 1.5,
 prior_loadings = c(1,1,1,1), 
 stop_reflection_invariance = TRUE,
 mcmc_parameters = list(
   chains = 1, 
   parallel_chains = 1, 
   refresh = 1, 
   iter_warmup = 1000, 
   iter_sampling = 1000,
   init=0, 
   max_treedepth = 12, 
   adapt_delta = 0.98)
)

# Check fit and loadings
res_np = summarize_strand_results(fit_np)


##########################################
alpha = apply(res_np$samples$srm_model_samples$loadings,2:3, mean)

for(m in 1:4){
print(paste(inv_logit(alpha[m,1]), ";", inv_logit(alpha[m,1] + alpha[m,2]))) # Prob of tie conditioning on latent connection
}

# Check latent network recovery
par(mfrow=c(1,5))
for(m in 1:4) image(outcome[[m]])
image(apply(res_np$samples$predicted_network_sample, 2:3, mean))



make_plot = function(X){
  df = X$summary

colnames(df) = c("Variable",  "Median",  "L",  "H",    "Mean",    "SD", "P", "rhat", "ess_bulk", "ess_tail")

df$Type = c("Loading", "Loading", "Loading", "Loading", "Loading", "Loading", "Loading", "Loading",
            "SD", "Slope","Slope", "Slope","Slope","Slope", "Slope","Slope",
            "SD", "Slope","Slope", "Slope","Slope","Slope", "Slope","Slope",
            "SD", "Slope", "Slope", "Slope", "Slope", 
            "Other", "Other", 
            "SD","SD","SD","SD",
            "Offset", "Offset", "Offset", "Offset","Offset", "Offset", "Offset", "Offset","Offset", "Offset", "Offset", "Offset","Offset", "Offset",
            "SD","Slope", "Slope", "Slope",
            "SD","Slope", "Slope", "Slope",
            "SD","Slope", "Slope", "Slope",
            "SD","Slope", 
            "Other",
            "Other","Other","Other","Other")

df$Category = c("Loading", "Loading", "Loading", "Loading", "Loading", "Loading", "Loading", "Loading",
                "Individual-level", "Individual-level","Individual-level", "Individual-level","Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Individual-level", "Individual-level", "Individual-level", "Individual-level","Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Individual-level", "Individual-level", "Individual-level", "Individual-level", "Individual-level", 
                "Individual-level", "Individual-level", 
                "Loading", "Loading", "Loading", "Loading",
                "Individual-level","Individual-level", "Individual-level", "Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Individual-level","Individual-level", "Individual-level", "Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Cluster-level","Cluster-level", "Cluster-level","Cluster-level",
                "Cluster-level", "Cluster-level","Cluster-level","Cluster-level",
                "Cluster-level","Cluster-level", "Cluster-level","Cluster-level",
                "Cluster-level","Cluster-level", 
                "Cluster-level",
                "Cluster-level","Cluster-level","Cluster-level","Cluster-level")

df$Category2 = c("Loading", "Loading", "Loading", "Loading", "Loading", "Loading", "Loading", "Loading",
                 "SD", "Sender","Sender", "Sender","Sender","Sender", "Sender","Sender",
                 "SD", "Receiver","Receiver", "Receiver","Receiver", "Receiver","Receiver", "Receiver",
                 "SD", "Dyadic", "Dyadic","Dyadic","Dyadic",
                 "Rho", "Rho", 
                 "SD","SD","SD","SD",
                 "Block", "Block", "Block", "Block","Block", "Block", "Block", "Block","Block", "Block", "Block", "Block","Block", "Block",
                 "SD", "Sender", "Sender","Sender",
                 "SD", "Receiver","Receiver", "Receiver",
                 "SD", "Within", "Within", "Within",
                 "SD","Between", 
                 "Within",
                 "Rho","Rho","Rho","Rho")

df$Median = as.numeric(as.character(df$Median))
df$L = as.numeric(as.character(df$L))
df$H = as.numeric(as.character(df$H))

df = df[which(df$Variable != "offset, Any to Any"),]

return(df)
}

df_np = make_plot(res_np)
df_np$Engine = "NumPyro"


testfit = ggplot(df_np, aes(x=Variable,y=Median,ymin=L,ymax=H, group=Engine, color=Engine))+ 
     geom_linerange(inewidth`=1.25, position = position_dodge(width = 0.5))+
     geom_point(size=2, position = position_dodge(width = 0.5))+
     geom_hline(aes(yintercept=0),color="black",linetype="dashed")+coord_flip() + facet_grid(Category+Category2 ~ . , scales ="free", space="free") +
     labs(x="Variable", y="Value") + theme(strip.text.x = element_text(size=12,face="bold"), 
     strip.text.y = element_text(size=12,face="bold"),axis.text=element_text(size=12),axis.title=element_text(size=14,
     face="bold"))+theme(strip.text.y = element_text(angle = 360)) +  theme(panel.spacing = unit(1, "lines")) +
      scale_color_manual(
      values = c("#E28B3E","#5DA2A0","#DF6866","#195A41")
     ) + theme(legend.position="none") + theme(legend.text=element_text(size=12)) 
testfit

