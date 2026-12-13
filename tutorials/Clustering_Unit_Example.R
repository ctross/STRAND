 library(STRAND)
 library(igraph)
 library(ggplot2)
 library(xtable)
 library(GGally)

 set.seed(1)
 V = 1            # One blocking variable
 G = 3            # Three categories in this variable
 N_id = 270       # Number of people
 N_cu = 70        # Number of households

 B = matrix(-19, nrow=G, ncol=G)
 diag(B) = -10.5 # Block matrix

 B[1,3] = -16.9
 B[3,2] = -13.9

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


  individual_effects=cbind(c(1.7, -2.3), c(-1.1, 0.99), c(1.2, 2.4))
  dyadic_effects=c(1.3, -0.8)
  cu_individual_effects=cbind(c(1.2, -1.3, 2.5),c(2.5, 2.5, -1.5))
  cu_dyadic_effects=c(-2.3, 1.8)
  sr_sigma = c(1.9, 0.8) 
  sr_rho = -0.5
  dr_sigma = 1.2
  dr_rho = 0.7
  cu_sr_sigma = c(0.3, 1.5, 1.2)
  cu_sr_mu = c(0, 0, 1.9)                                                      
  cu_sr_rho = matrix(c(1.00,  0.59,  0.34, 0.59,  1.00, -0.55, 0.34, -0.55,  1.00), nrow = 3, byrow = TRUE)
  cu_dr_sigma = 3.3
  cu_dr_rho = 0.7
 
 A = simulate_sbm_plus_srm_cu_network(
                          N_id = N_id, 
                          N_cu=N_cu, 
                          CU=CU, 
                          B=list(B=B), 
                          V=V, 
                          groups=data.frame(Clan=factor(Clan)),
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
                          mode="bernoulli"
                                )

 Net = graph_from_adjacency_matrix(A$network, mode = c("directed"))
 V(Net)$color = c("turquoise4","gray13", "goldenrod3")[A$group_ids$Clan]

 bob = ggnet2(Net, size = 6, color = "color",layout.par = list(repulse.rad = 10, area = 300))
 bob



block_stuff = data.frame(Clan=factor(Clan))
individual_covariates = data.frame(IndID=paste0("Ind_", c(1:N_id)), ClusterID=paste0("Group_", CU), Emeralds = dd$Emeralds, Gold = dd$Gold, Freckles = dd$Freckles)
dyadic_covariates = list(IncomeDifference = IncomeDifference, KindnessDifference = KindnessDifference)
cu_individual_covariates = data.frame(Land = standardize_strand(cu$Land), Trees = cu$Trees)
cu_dyadic_covariates = list(Distance = Distance, WealthDifference = WealthDifference)

rownames(block_stuff) = rownames(individual_covariates) = individual_covariates$IndID
rownames(A$network) = colnames(A$network) = individual_covariates$IndID

for(s in 1:2){
  colnames(dyadic_covariates[[s]]) = rownames(dyadic_covariates[[s]]) = individual_covariates$IndID
}

rownames(cu_individual_covariates) = paste0("Group_", c(1:N_cu))

for(s in 1:2){
  colnames(cu_dyadic_covariates[[s]]) = rownames(cu_dyadic_covariates[[s]]) = paste0("Group_", c(1:N_cu))
}


 dat = make_strand_data(outcome = list(Outcome=A$network),
                        cu_ID = "ClusterID",
                        block_covariates = block_stuff, 
                        individual_covariates = individual_covariates, 
                        dyadic_covariates = dyadic_covariates,
                        cu_individual_covariates = cu_individual_covariates, 
                        cu_dyadic_covariates = cu_dyadic_covariates,
                        outcome_mode="bernoulli",
                        link_mode="logit"
                        )


fit_np = fit_block_plus_social_relations_cu_model(data=dat,
                                               block_regression = ~ Clan,
                                               focal_regression = ~ Emeralds + Gold + Freckles,
                                               target_regression = ~ Emeralds + Gold + Freckles,
                                               dyad_regression = ~ IncomeDifference + KindnessDifference,
                                               cu_focal_regression = ~ Land + Trees,
                                               cu_target_regression = ~ Land + Trees,
                                               cu_within_regression = ~ Land + Trees,
                                               cu_between_regression = ~ Distance + WealthDifference,
                                               mode="numpyro",
                                               mcmc_parameters = list(chains = 1, parallel_chains = 1, refresh = 1,
                                                                          iter_warmup = 1000, iter_sampling = 1000,
                                                                          max_treedepth = NULL, adapt_delta = 0.98)
)


res_np = summarize_strand_results(fit_np)

fit_stan = fit_block_plus_social_relations_cu_model(data=dat,
                                               block_regression = ~ Clan,
                                               focal_regression = ~ Emeralds + Gold + Freckles,
                                               target_regression = ~ Emeralds + Gold + Freckles,
                                               dyad_regression = ~ IncomeDifference + KindnessDifference,
                                               cu_focal_regression = ~ Land + Trees,
                                               cu_target_regression = ~ Land + Trees,
                                               cu_within_regression = ~ Land + Trees,
                                               cu_between_regression = ~ Distance + WealthDifference,
                                               mode="mcmc",
                                               mcmc_parameters = list(chains = 1, parallel_chains = 1, refresh = 1,
                                                                          iter_warmup = 1000, iter_sampling = 1000,
                                                                          max_treedepth = NULL, adapt_delta = 0.98)
)


df = res_np$summary
colnames(df) = c("Variable",  "Median",  "L",  "H",    "Mean",    "SD", "P", "rhat", "ess_bulk", "ess_tail")

df$Type = c("SD", "Slope","Slope", "Slope",
            "SD", "Slope","Slope", "Slope",
            "SD", "Slope", "Slope", "Other", "Other", "SD",
            "Offset", "Offset", "Offset", "Offset","Offset", "Offset", "Offset", "Offset","Offset", "Offset",
            "SD","Slope", "Slope",
            "SD", "Slope","Slope", 
            "SD","Slope", "Slope",
            "SD","Slope", "Slope",
            "Other",
            "Other","Other","Other","Other")

df$Category = c("Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Individual-level", "Individual-level", "Individual-level", "Individual-level",
                "Individual-level", "Individual-level", "Individual-level", "Individual-level", "Individual-level", "Individual-level",
                "Individual-level", "Individual-level", "Individual-level", "Individual-level","Individual-level", "Individual-level", "Individual-level", "Individual-level","Individual-level", "Individual-level",
                "Cluster-level","Cluster-level", "Cluster-level",
                "Cluster-level", "Cluster-level","Cluster-level", 
                "Cluster-level","Cluster-level", "Cluster-level",
                "Cluster-level","Cluster-level", "Cluster-level",
                "Cluster-level","Cluster-level","Cluster-level","Cluster-level","Cluster-level")

df$Category2 = c("SD", "Sender","Sender", "Sender",
                 "SD", "Receiver","Receiver", "Receiver",
                 "SD", "Dyadic", "Dyadic", "Rho", "Rho", "SD",
                 "Block", "Block", "Block", "Block","Block", "Block", "Block", "Block","Block", "Block",
                 "SD", "Sender", "Sender",
                 "SD", "Receiver","Receiver", 
                 "SD","Within", "Within",
                 "SD","Between", "Between",
                 "Within",
                 "Rho","Rho","Rho","Rho")

Offset = -8.9   # The data had no intercept parameter, but the model does, so we have to shift these data points

df$True = c(sr_sigma[1], individual_effects[1,],
            sr_sigma[2], individual_effects[2,],
            dr_sigma, dyadic_effects, sr_rho, dr_rho, NA,
            Offset-Offset, B[1,]-Offset, B[2,]-Offset, B[3,]-Offset,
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

testfit = ggplot(df,aes(x=Variable,y=Median,ymin=L,ymax=H, group=Type, color=Type))+ 
     geom_linerange(size=1.25, position = position_dodge(width = 0.5))+
     geom_point(size=2, position = position_dodge(width = 0.5))+
     geom_point(aes(x=Variable,y=True),size=2, position = position_dodge(width = 0.5), color="darkred")+
     geom_hline(aes(yintercept=0),color="black",linetype="dashed")+coord_flip() + facet_grid(Category+Category2 ~ . , scales ="free", space="free") +
     labs(x="Variable", y="Value") + theme(strip.text.x = element_text(size=12,face="bold"), 
     strip.text.y = element_text(size=12,face="bold"),axis.text=element_text(size=12),axis.title=element_text(size=14,
     face="bold"))+theme(strip.text.y = element_text(angle = 360)) +  theme(panel.spacing = unit(1, "lines")) +
      scale_color_manual(
      values = c("#E28B3E","#5DA2A0","#DF6866","#195A41")
     ) + theme(legend.position="none") + theme(legend.text=element_text(size=12)) 
testfit



