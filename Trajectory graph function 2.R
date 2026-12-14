
#This is a function that will create fitted graphs for trajectories
#including regression intervals for linear mixed effects models

#Plots will display different lines for the two groups of the chosen binary
#split variable (only designed for split variable to be binary 0/1)


traj_graph_nacc <- function (dat, baseline_dat, split,
                        title="Insert figure title",outcome,
                        seed=1046898,graph_groups=2) {
  
  
  #libraries
  library(lme4)
  library(lmerTest)
  library(table1)
  library(dplyr)
  library(tidyr)
  library(merTools)
  library(ggplot2)
  library(rlang)
  
  split_var<-sym(split)
  outcome_var<-sym(outcome)
  outcome_name<-ifelse(outcome=="PHC_MEM","Memory",
                       ifelse(outcome=="PHC_EXF","Executive Function",
                              ifelse(outcome=="PHC_LAN","Language","Unknown Outcome")))
  
  
  #main lmer model using real data
  #this model uses continuous versions of binary variables so that we can 
  #fit the model using just proportions in the future when we're estimating
  #average model trajectory (because R can't do math with factors)
  
  formula_str <- paste0(outcome_var, " ~ time_fmbsl + NACCAGEB + RACE_cont + EDUC+
SEX_cont + Post_MCI + HYPERTEN_cont + DIABETES_cont + NACCTBI_cont + 
SMOKYRS + BMI_bin + PDb4CI + NACCNE4s_cont +
SEX_cont*time_fmbsl + NACCNE4s_cont*time_fmbsl + PDb4CI*time_fmbsl +
time_fmbsl*Post_MCI + SEX_cont*Post_MCI + NACCNE4s_cont*Post_MCI+ PDb4CI*Post_MCI +
SEX_cont*time_fmbsl*Post_MCI + NACCNE4s_cont*time_fmbsl*Post_MCI+
PDb4CI*time_fmbsl*Post_MCI + (time_fmbsl|NACCID)")
  
  lmer_model <- lmer(as.formula(formula_str), data = dat)
  
  #creating medians and proportions of variables to use in average model fit
  #trajectory graphs
  time_points<-median(table(dat$NACCID))
  
  #variables that we're adjusting for- checking to see if graph split by
  #the variable first, if yes using all levels for that variable, if not
  #using mean/median
  #split option only for binary variables right now
  NACCAGEB<-rep(median(baseline_dat$NACCAGEB),time_points*graph_groups)
  time_fmbsl<-rep(seq(1:time_points),graph_groups)
  time_fmbsl<-time_fmbsl-1
  RACE_cont<-rep(sum(baseline_dat$RACE_bin=="Non-White",na.rm=TRUE)/nrow(baseline_dat),
                 time_points*graph_groups)
  EDUC<-rep(median(baseline_dat$EDUC,na.rm=TRUE),time_points*graph_groups)
  SMOKYRS<-rep(median(baseline_dat$SMOKYRS,na.rm = TRUE),time_points*graph_groups)
  
  if (split == "SEX_cont") {
    SEX_cont <- c(rep(0, time_points), rep(1, time_points))
  } else {
    SEX_cont <- rep(
      sum(baseline_dat$SEX == "Female", na.rm = TRUE) / nrow(baseline_dat),
      time_points * graph_groups
    )
  }
  
  HYPERTEN_cont<-rep(sum(baseline_dat$HYPERTEN=="Yes",na.rm=TRUE)/nrow(baseline_dat),
                     time_points*graph_groups)
  DIABETES_cont<-rep(sum(baseline_dat$DIABETES=="Yes",na.rm=TRUE)/nrow(baseline_dat),
                     time_points*graph_groups)
  NACCTBI_cont<-rep(sum(baseline_dat$NACCTBI=="Yes",na.rm=TRUE)/nrow(baseline_dat),
                    time_points*graph_groups)
  BMI_bin<-rep(sum(baseline_dat$BMI_bin=="Obese",na.rm=TRUE)/nrow(baseline_dat),
               time_points*graph_groups)
  if (split == "PDb4CI") {
    PDb4CI <- c(rep(0, time_points), rep(1, time_points))
  } else {
    PDb4CI <- rep(
      sum(baseline_dat$PDb4CI == "Yes", na.rm = TRUE) / nrow(baseline_dat),
      time_points * graph_groups
    )
  }
  if (split == "NACCNE4s_cont") {
    NACCNE4s_cont <- c(rep(0, time_points), rep(1, time_points))
  } else {
    NACCNE4s_cont <- rep(
      sum(baseline_dat$NACCNE4S_bin == "1 or 2 alleles", na.rm = TRUE) / nrow(baseline_dat),
      time_points * graph_groups
    )
  }
  #Getting Post_MCI conversion median visit number to include spline
  clean_dat2<-dat %>% group_by(NACCID) %>% 
    mutate(first_post=Post_MCI-lag(Post_MCI)==1)
  med_switch<-median(clean_dat2$NACCVNUM[clean_dat2$first_post==TRUE],na.rm=TRUE)
  Post_MCI<-rep(c(rep(0,med_switch-1),rep(1,median(table(dat$NACCID))-
                                            (med_switch-1))),graph_groups)
  
  #now creating interaction terms so we can solve for fitted mean
  SEX_cont_time_fmbsl<-SEX_cont*time_fmbsl
  NACCNE4s_cont_time_fmbsl<-NACCNE4s_cont*time_fmbsl
  PDb4CI_time_fmbsl<-PDb4CI*time_fmbsl
  time_fmbsl_Post_MCI<-time_fmbsl*Post_MCI
  SEX_cont_Post_MCI<-SEX_cont*Post_MCI
  NACCNE4s_cont_Post_MCI<-NACCNE4s_cont*Post_MCI
  PDb4CI_Post_MCI<-PDb4CI*Post_MCI
  SEX_cont_time_fmbsl_Post_MCI<-SEX_cont*time_fmbsl*Post_MCI
  NACCNE4s_cont_time_fmbsl_Post_MCI<-NACCNE4s_cont*time_fmbsl*Post_MCI
  PDb4CI_time_fmbsl_Post_MCI<-PDb4CI*time_fmbsl*Post_MCI
  
  #creating data frame for fitted/predicted modeling
  preddat<-as.data.frame(cbind(time_fmbsl,NACCAGEB,RACE_cont,EDUC,SEX_cont,Post_MCI,
                               HYPERTEN_cont,DIABETES_cont,NACCTBI_cont,SMOKYRS,BMI_bin,PDb4CI,
                               NACCNE4s_cont,SEX_cont_time_fmbsl, NACCNE4s_cont_time_fmbsl,
                               PDb4CI_time_fmbsl,time_fmbsl_Post_MCI, SEX_cont_Post_MCI,
                               NACCNE4s_cont_Post_MCI,PDb4CI_Post_MCI,
                               SEX_cont_time_fmbsl_Post_MCI,NACCNE4s_cont_time_fmbsl_Post_MCI,
                               PDb4CI_time_fmbsl_Post_MCI))
  
  #calculating predicted point estimates
  pred_est <- as.matrix(preddat) %*% as.numeric(fixef(lmer_model)[-1]) + fixef(lmer_model)[1]
  
  #calculating variance for each time point
  Z <- matrix(c(rep(1,time_points),preddat$fu_time.x[1:time_points]),nrow=time_points,ncol=2)
  G <- as.matrix(VarCorr(lmer_model)$NACCID)
  R <- diag(sigma(lmer_model)^2,nrow=time_points)
  vcovmod<-(Z %*% G %*% t(Z)) + R
  varsmod<-diag(vcovmod)
  
  #calculating sample sizes at each time point for each group
  sample_sizes<-model.frame(lmer_model) %>% group_by(time_fmbsl,!!split_var) %>% 
    summarise(n=n(),.groups="drop")
  sample_sizes$time_disc<-cut(sample_sizes$time_fmbsl,breaks=c(0,seq(1.5,time_points+0.5)))
  sample_sizes<-sample_sizes %>% group_by(time_disc,!!split_var) %>% 
    summarise(n_disc=n(),.groups="drop")
  sample_sizes <- sample_sizes[!is.na(sample_sizes$time_disc),] %>% 
    arrange(!!split_var)
  
  #calculating upper and lower confidence bounds for each time point
  gdat<-as.data.frame(cbind(pred_est,preddat$time_fmbsl,
                            preddat[[split_var]],c(varsmod,varsmod),sample_sizes$n_disc))
  colnames(gdat)<-c("pred_est","time","group","var","n_disc")
  gdat$lcl<-gdat$pred_est-(1.96*(sqrt(gdat$var)/sqrt(gdat$n_disc)))
  gdat$ucl<-gdat$pred_est+(1.96*(sqrt(gdat$var)/sqrt(gdat$n_disc))) 
  
  # pred<-predict(lmer_model,preddat,se=T)
  # 
  # tval<-qt(0.975,df=pred$df)
  # 
  # cl_length<-pred$se.fit*tval
  # 
  # #creating graphing data
  # cl_l<-pred$fit-(0.5*cl_length)
  # cl_u<-pred$fit+(0.5*cl_length)
  # 
  # graph_dat <- data.frame(V1 = pred$fit,
  #   cl_l = cl_l,cl_u = cl_u,
  #   group = preddat[[split_var]],
  #   time_fmbsl = time_fmbsl)
  
  
  #creating custom legend labels for each split by variable
  legend_labs<-vector()
  if (split == "PDb4CI") {
    legend_labs <- c("MCI before Parkinsonism",
                     "Parkinsonism before MCI")
  } else if (split == "SEX_cont") {
    legend_labs <- c("Male", "Female")
  } else {
    legend_labs <- c("0 e4 alleles", "1 or 2 e4 alleles")
  }
  
  
  #creating plot
  
  plot<-ggplot(gdat[gdat$time %in% c(0,2,4),], aes(x = time, y = pred_est,
                         color = as.factor(group),
                        group = as.factor(group))) +
         geom_ribbon(aes(ymin = lcl, ymax = ucl,
                                fill = as.factor(group)),
              alpha = 0.2, color = NA ) +
         geom_line(size = 1) +
       geom_point(size = 2) +
         scale_x_continuous(breaks = 0:4) +
         theme_minimal() +
         annotate("segment", x = 2, xend = 2,
                                 y = quantile(gdat$pred_est[gdat$time==2], 0.01, na.rm=TRUE) - 0.25,
                                 yend = quantile(gdat$pred_est[gdat$time==2], 0.01, na.rm=TRUE) - 0.1,
                                 arrow = arrow(type = "open", length = unit(0.2, "inches")),
                                 color = "black", linewidth = 1) +
         annotate("text", x = 2, y = quantile(gdat$pred_est[gdat$time==2], 0.01, na.rm=TRUE) - 0.28,
                                 label = "MCI", color = "black", size = 5, hjust = 0.5) +
         ylab(paste0("Standardized ", outcome_name, " Factor Score")) +
         xlab("Time (years)") + ggtitle(title) + theme(legend.position = c(0.35, 0.05)) +
        labs(color = NULL, fill = NULL) +
         scale_color_manual(values = c("cornflowerblue", "salmon"),labels = legend_labs) +
         scale_fill_manual(values = c("cornflowerblue", "salmon"),labels = legend_labs)

  
  return(plot)
  
}

