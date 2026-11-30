## NLP script for internal validation

## Load packages
library(tidyverse)
library(lubridate)
library(glmnet)
library(CalibrationCurves)
library(ggthemes)
library(boot)
options(scipen=999, digits=3)

## Load datasets
setwd('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes')
E1 <- read.csv('ELEMENT_NLP_add-on_complete_case.csv')
E2 <- read.csv('ELEMENT_NLP_add-on_imputed.csv')
E3 <- read.csv('ELEMENT_NLP_add-on_replaced.csv')

# Define factor levels
E1 <- E1 %>%
  mutate(
    geslacht = factor(geslacht, levels = c('M', 'V')),
    aant_hvz = factor(aant_hvz, levels = c('0', '1', '2')),
    start_icpc = factor(start_icpc, levels = c('R81', 'R78')),
    dyspnoea = factor(dyspnoea, levels = c('0', '1', '2')),
    fever = factor(fever, levels = c('0', '1', '2')),
    cough = factor(cough, levels = c('0', '1', '2')),
    confusion = factor(confusion, levels = c('0', '1', '2')),
    chest_pain = factor(chest_pain, levels = c('0', '1', '2')),
    chills = factor(chills, levels = c('0', '1', '2')),
    ill_appearance = factor(ill_appearance, levels = c('0', '1', '2')),
    crackles = factor(crackles, levels = c('0', '1', '2')),
    sputum = factor(sputum, levels = c('0', '1', '2'))
  )
E2 <- E2 %>%
  mutate(
    geslacht = factor(geslacht, levels = c('M', 'V')),
    aant_hvz = factor(aant_hvz, levels = c('0', '1', '2')),
    start_icpc = factor(start_icpc, levels = c('R81', 'R78')),
    dyspnoea = factor(dyspnoea, levels = c('0', '1', '2')),
    fever = factor(fever, levels = c('0', '1', '2')),
    cough = factor(cough, levels = c('0', '1', '2')),
    confusion = factor(confusion, levels = c('0', '1', '2')),
    chest_pain = factor(chest_pain, levels = c('0', '1', '2')),
    chills = factor(chills, levels = c('0', '1', '2')),
    ill_appearance = factor(ill_appearance, levels = c('0', '1', '2')),
    crackles = factor(crackles, levels = c('0', '1', '2')),
    sputum = factor(sputum, levels = c('0', '1', '2'))
  )
E3 <- E3 %>%
  mutate(
    geslacht = factor(geslacht, levels = c('M', 'V')),
    aant_hvz = factor(aant_hvz, levels = c('0', '1', '2')),
    start_icpc = factor(start_icpc, levels = c('R81', 'R78')),
    dyspnoea = factor(dyspnoea, levels = c('0', '1')),
    fever = factor(fever, levels = c('0', '1')),
    cough = factor(cough, levels = c('0', '1')),
    confusion = factor(confusion, levels = c('0', '1')),
    chest_pain = factor(chest_pain, levels = c('0', '1')),
    chills = factor(chills, levels = c('0', '1')),
    ill_appearance = factor(ill_appearance, levels = c('0', '1')),
    crackles = factor(crackles, levels = c('0', '1')),
    sputum = factor(sputum, levels = c('0', '1'))
  )

## Write internal validation functions
# Create list of functions
internal_val <- list()
internal_val$basic_cc <- NA
internal_val$clinical_cc <- NA
internal_val$basic_imp <- NA
internal_val$clinical_imp <- NA
internal_val$basic_rep <- NA
internal_val$clinical_rep <- NA

# basic_cc model
internal_val$basic_cc <- function(data, indices) {
  # Create model matrices, x = bootstrap sample, y = original development cohort
  d <- data[indices,]
  x <- model.matrix(model1_outcome ~ leeftijd*geslacht + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = d)[,-1]
  y <- model.matrix(model1_outcome ~ leeftijd*geslacht + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = data)[,-1]
  
  # Fit bootstrap model using elastic net with alpha = 0.5
  fit <- cv.glmnet(x = x, # Cross-validate to find optimal lambda (hyperparameter tuning)
                   y = d$model1_outcome,
                   data = d,
                   family = 'binomial',
                   alpha = 0.5,
                   type.measure = 'deviance',
                   nfolds = 10)
  
  # Create table to store predictions (b = bootstrap, o = original)
  table_pred_b <- data.frame(matrix(nrow = nrow(d), ncol = 1))
  table_pred_b$model1_outcome <- d$model1_outcome
  table_pred_o <- data.frame(matrix(nrow = nrow(data), ncol = 1))
  table_pred_o$model1_outcome <- data$model1_outcome
  
  # Store predictions based on bootstrapped data (apparent bootstrap performance)
  table_pred_b[,1] <- as.numeric(predict(fit, newx = x, type = 'response', s = 'lambda.min'))
  
  # Store preductions based on original data
  table_pred_o[,1] <- as.numeric(predict(fit, newx = y, type = 'response', s = 'lambda.min'))
  
  # Calculate performance measures in bootstrapped data (apparent bootstrap performance)
  perf_b <- val.prob.ci.2(p = table_pred_b[,1], y = table_pred_b$model1_outcome)
  auc_b <- perf_b$Cindex[[1]]
  rsq_b <- perf_b$stats[[3]]
  intercept_b <- perf_b$Calibration$Intercept[[1]]
  slope_b <- perf_b$Calibration$Slope[[1]]
  # Calculate performance measures in original data
  perf_o <- val.prob.ci.2(p = table_pred_o[,1], y = table_pred_o$model1_outcome)
  auc_o <- perf_o$Cindex[[1]]
  rsq_o <- perf_o$stats[[3]]
  intercept_o <- perf_o$Calibration$Intercept[[1]]
  slope_o <- perf_o$Calibration$Slope[[1]]
  # Calculate apparent-minus-test optimism per performance estimate
  auc <- auc_b - auc_o
  rsq <- rsq_b - rsq_o
  intercept <- intercept_b - intercept_o
  slope <- slope_b - slope_o
  return(c(auc, rsq, intercept, slope, auc_b, intercept_b, slope_b))
}

# clinical_cc model
internal_val$clinical_cc <- function(data, indices) {
  # Create model matrices, x = bootstrap sample, y = original development cohort
  d <- data[indices,]
  x <- model.matrix(model1_outcome ~ leeftijd*geslacht + aant_hvz + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + start_icpc + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = d)[,-1]
  y <- model.matrix(model1_outcome ~ leeftijd*geslacht + aant_hvz + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + start_icpc + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = data)[,-1]
  
  # Fit bootstrap model using elastic net with alpha = 0.5
  fit <- cv.glmnet(x = x, # Cross-validate to find optimal lambda (hyperparameter tuning)
                   y = d$model1_outcome,
                   data = d,
                   family = 'binomial',
                   alpha = 0.5,
                   type.measure = 'deviance',
                   nfolds = 10)
  
  # Create table to store predictions (b = bootstrap, o = original)
  table_pred_b <- data.frame(matrix(nrow = nrow(d), ncol = 1))
  table_pred_b$model1_outcome <- d$model1_outcome
  table_pred_o <- data.frame(matrix(nrow = nrow(data), ncol = 1))
  table_pred_o$model1_outcome <- data$model1_outcome
  
  # Store predictions based on bootstrapped data (apparent bootstrap performance)
  table_pred_b[,1] <- as.numeric(predict(fit, newx = x, type = 'response', s = 'lambda.min'))
  
  # Store preductions based on original data
  table_pred_o[,1] <- as.numeric(predict(fit, newx = y, type = 'response', s = 'lambda.min'))
  
  # Calculate performance measures in bootstrapped data (apparent bootstrap performance)
  perf_b <- val.prob.ci.2(p = table_pred_b[,1], y = table_pred_b$model1_outcome)
  auc_b <- perf_b$Cindex[[1]]
  rsq_b <- perf_b$stats[[3]]
  intercept_b <- perf_b$Calibration$Intercept[[1]]
  slope_b <- perf_b$Calibration$Slope[[1]]
  # Calculate performance measures in original data
  perf_o <- val.prob.ci.2(p = table_pred_o[,1], y = table_pred_o$model1_outcome)
  auc_o <- perf_o$Cindex[[1]]
  rsq_o <- perf_o$stats[[3]]
  intercept_o <- perf_o$Calibration$Intercept[[1]]
  slope_o <- perf_o$Calibration$Slope[[1]]
  # Calculate apparent-minus-test optimism per performance estimate
  auc <- auc_b - auc_o
  rsq <- rsq_b - rsq_o
  intercept <- intercept_b - intercept_o
  slope <- slope_b - slope_o
  return(c(auc, rsq, intercept, slope, auc_b, intercept_b, slope_b))
}

# basic_imp model
internal_val$basic_imp <- function(data, indices) {
  # Create model matrices, x = bootstrap sample, y = original development cohort
  d <- data[indices,]
  x <- model.matrix(model1_outcome ~ leeftijd*geslacht + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = d)[,-1]
  y <- model.matrix(model1_outcome ~ leeftijd*geslacht + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = data)[,-1]
  
  # Fit bootstrap model using elastic net with alpha = 0.5
  fit <- cv.glmnet(x = x, # Cross-validate to find optimal lambda (hyperparameter tuning)
                   y = d$model1_outcome,
                   data = d,
                   family = 'binomial',
                   alpha = 0.5,
                   type.measure = 'deviance',
                   nfolds = 10)
  
  # Create table to store predictions (b = bootstrap, o = original)
  table_pred_b <- data.frame(matrix(nrow = nrow(d), ncol = 1))
  table_pred_b$model1_outcome <- d$model1_outcome
  table_pred_o <- data.frame(matrix(nrow = nrow(data), ncol = 1))
  table_pred_o$model1_outcome <- data$model1_outcome
  
  # Store predictions based on bootstrapped data (apparent bootstrap performance)
  table_pred_b[,1] <- as.numeric(predict(fit, newx = x, type = 'response', s = 'lambda.min'))
  
  # Store preductions based on original data
  table_pred_o[,1] <- as.numeric(predict(fit, newx = y, type = 'response', s = 'lambda.min'))
  
  # Calculate performance measures in bootstrapped data (apparent bootstrap performance)
  perf_b <- val.prob.ci.2(p = table_pred_b[,1], y = table_pred_b$model1_outcome)
  auc_b <- perf_b$Cindex[[1]]
  rsq_b <- perf_b$stats[[3]]
  intercept_b <- perf_b$Calibration$Intercept[[1]]
  slope_b <- perf_b$Calibration$Slope[[1]]
  # Calculate performance measures in original data
  perf_o <- val.prob.ci.2(p = table_pred_o[,1], y = table_pred_o$model1_outcome)
  auc_o <- perf_o$Cindex[[1]]
  rsq_o <- perf_o$stats[[3]]
  intercept_o <- perf_o$Calibration$Intercept[[1]]
  slope_o <- perf_o$Calibration$Slope[[1]]
  # Calculate apparent-minus-test optimism per performance estimate
  auc <- auc_b - auc_o
  rsq <- rsq_b - rsq_o
  intercept <- intercept_b - intercept_o
  slope <- slope_b - slope_o
  return(c(auc, rsq, intercept, slope, auc_b, intercept_b, slope_b))
}

# clinical_imp model
internal_val$clinical_imp <- function(data, indices) {
  # Create model matrices, x = bootstrap sample, y = original development cohort
  d <- data[indices,]
  x <- model.matrix(model1_outcome ~ leeftijd*geslacht + aant_hvz + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + start_icpc + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = d)[,-1]
  y <- model.matrix(model1_outcome ~ leeftijd*geslacht + aant_hvz + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + start_icpc + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = data)[,-1]
  
  # Fit bootstrap model using elastic net with alpha = 0.5
  fit <- cv.glmnet(x = x, # Cross-validate to find optimal lambda (hyperparameter tuning)
                   y = d$model1_outcome,
                   data = d,
                   family = 'binomial',
                   alpha = 0.5,
                   type.measure = 'deviance',
                   nfolds = 10)
  
  # Create table to store predictions (b = bootstrap, o = original)
  table_pred_b <- data.frame(matrix(nrow = nrow(d), ncol = 1))
  table_pred_b$model1_outcome <- d$model1_outcome
  table_pred_o <- data.frame(matrix(nrow = nrow(data), ncol = 1))
  table_pred_o$model1_outcome <- data$model1_outcome
  
  # Store predictions based on bootstrapped data (apparent bootstrap performance)
  table_pred_b[,1] <- as.numeric(predict(fit, newx = x, type = 'response', s = 'lambda.min'))
  
  # Store preductions based on original data
  table_pred_o[,1] <- as.numeric(predict(fit, newx = y, type = 'response', s = 'lambda.min'))
  
  # Calculate performance measures in bootstrapped data (apparent bootstrap performance)
  perf_b <- val.prob.ci.2(p = table_pred_b[,1], y = table_pred_b$model1_outcome)
  auc_b <- perf_b$Cindex[[1]]
  rsq_b <- perf_b$stats[[3]]
  intercept_b <- perf_b$Calibration$Intercept[[1]]
  slope_b <- perf_b$Calibration$Slope[[1]]
  # Calculate performance measures in original data
  perf_o <- val.prob.ci.2(p = table_pred_o[,1], y = table_pred_o$model1_outcome)
  auc_o <- perf_o$Cindex[[1]]
  rsq_o <- perf_o$stats[[3]]
  intercept_o <- perf_o$Calibration$Intercept[[1]]
  slope_o <- perf_o$Calibration$Slope[[1]]
  # Calculate apparent-minus-test optimism per performance estimate
  auc <- auc_b - auc_o
  rsq <- rsq_b - rsq_o
  intercept <- intercept_b - intercept_o
  slope <- slope_b - slope_o
  return(c(auc, rsq, intercept, slope, auc_b, intercept_b, slope_b))
}

# basic_rep model
internal_val$basic_rep <- function(data, indices) {
  # Create model matrices, x = bootstrap sample, y = original development cohort
  d <- data[indices,]
  x <- model.matrix(model1_outcome ~ leeftijd*geslacht + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = d)[,-1]
  y <- model.matrix(model1_outcome ~ leeftijd*geslacht + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = data)[,-1]
  
  # Fit bootstrap model using elastic net with alpha = 0.5
  fit <- cv.glmnet(x = x, # Cross-validate to find optimal lambda (hyperparameter tuning)
                   y = d$model1_outcome,
                   data = d,
                   family = 'binomial',
                   alpha = 0.5,
                   type.measure = 'deviance',
                   nfolds = 10)
  
  # Create table to store predictions (b = bootstrap, o = original)
  table_pred_b <- data.frame(matrix(nrow = nrow(d), ncol = 1))
  table_pred_b$model1_outcome <- d$model1_outcome
  table_pred_o <- data.frame(matrix(nrow = nrow(data), ncol = 1))
  table_pred_o$model1_outcome <- data$model1_outcome
  
  # Store predictions based on bootstrapped data (apparent bootstrap performance)
  table_pred_b[,1] <- as.numeric(predict(fit, newx = x, type = 'response', s = 'lambda.min'))
  
  # Store preductions based on original data
  table_pred_o[,1] <- as.numeric(predict(fit, newx = y, type = 'response', s = 'lambda.min'))
  
  # Calculate performance measures in bootstrapped data (apparent bootstrap performance)
  perf_b <- val.prob.ci.2(p = table_pred_b[,1], y = table_pred_b$model1_outcome)
  auc_b <- perf_b$Cindex[[1]]
  rsq_b <- perf_b$stats[[3]]
  intercept_b <- perf_b$Calibration$Intercept[[1]]
  slope_b <- perf_b$Calibration$Slope[[1]]
  # Calculate performance measures in original data
  perf_o <- val.prob.ci.2(p = table_pred_o[,1], y = table_pred_o$model1_outcome)
  auc_o <- perf_o$Cindex[[1]]
  rsq_o <- perf_o$stats[[3]]
  intercept_o <- perf_o$Calibration$Intercept[[1]]
  slope_o <- perf_o$Calibration$Slope[[1]]
  # Calculate apparent-minus-test optimism per performance estimate
  auc <- auc_b - auc_o
  rsq <- rsq_b - rsq_o
  intercept <- intercept_b - intercept_o
  slope <- slope_b - slope_o
  return(c(auc, rsq, intercept, slope, auc_b, intercept_b, slope_b))
}

# clinical_rep model
internal_val$clinical_rep <- function(data, indices) {
  # Create model matrices, x = bootstrap sample, y = original development cohort
  d <- data[indices,]
  x <- model.matrix(model1_outcome ~ leeftijd*geslacht + aant_hvz + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + start_icpc + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = d)[,-1]
  y <- model.matrix(model1_outcome ~ leeftijd*geslacht + aant_hvz + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + start_icpc + dyspnoea + fever + cough + confusion + chest_pain + chills + ill_appearance + crackles + sputum, data = data)[,-1]
  
  # Fit bootstrap model using elastic net with alpha = 0.5
  fit <- cv.glmnet(x = x, # Cross-validate to find optimal lambda (hyperparameter tuning)
                   y = d$model1_outcome,
                   data = d,
                   family = 'binomial',
                   alpha = 0.5,
                   type.measure = 'deviance',
                   nfolds = 10)
  
  # Create table to store predictions (b = bootstrap, o = original)
  table_pred_b <- data.frame(matrix(nrow = nrow(d), ncol = 1))
  table_pred_b$model1_outcome <- d$model1_outcome
  table_pred_o <- data.frame(matrix(nrow = nrow(data), ncol = 1))
  table_pred_o$model1_outcome <- data$model1_outcome
  
  # Store predictions based on bootstrapped data (apparent bootstrap performance)
  table_pred_b[,1] <- as.numeric(predict(fit, newx = x, type = 'response', s = 'lambda.min'))
  
  # Store preductions based on original data
  table_pred_o[,1] <- as.numeric(predict(fit, newx = y, type = 'response', s = 'lambda.min'))
  
  # Calculate performance measures in bootstrapped data (apparent bootstrap performance)
  perf_b <- val.prob.ci.2(p = table_pred_b[,1], y = table_pred_b$model1_outcome)
  auc_b <- perf_b$Cindex[[1]]
  rsq_b <- perf_b$stats[[3]]
  intercept_b <- perf_b$Calibration$Intercept[[1]]
  slope_b <- perf_b$Calibration$Slope[[1]]
  # Calculate performance measures in original data
  perf_o <- val.prob.ci.2(p = table_pred_o[,1], y = table_pred_o$model1_outcome)
  auc_o <- perf_o$Cindex[[1]]
  rsq_o <- perf_o$stats[[3]]
  intercept_o <- perf_o$Calibration$Intercept[[1]]
  slope_o <- perf_o$Calibration$Slope[[1]]
  # Calculate apparent-minus-test optimism per performance estimate
  auc <- auc_b - auc_o
  rsq <- rsq_b - rsq_o
  intercept <- intercept_b - intercept_o
  slope <- slope_b - slope_o
  return(c(auc, rsq, intercept, slope, auc_b, intercept_b, slope_b))
}

# Bootstrapping
n_bootstrap = 1000
set.seed(123)
boot_basic_cc <- boot(data = E1, statistic = internal_val$basic_cc, R = n_bootstrap)
boot_clinical_cc <- boot(data = E1, statistic = internal_val$clinical_cc, R = n_bootstrap)
boot_basic_imp <- boot(data = E2, statistic = internal_val$basic_imp, R = n_bootstrap)
boot_clinical_imp <- boot(data = E2, statistic = internal_val$clinical_imp, R = n_bootstrap)
boot_basic_rep <- boot(data = E3, statistic = internal_val$basic_rep, R = n_bootstrap)
boot_clinical_rep <- boot(data = E3, statistic = internal_val$clinical_rep, R = n_bootstrap)

# Create dataframe to store results, subtract mean optimism from apparent model performance to obtain optimism-corrected
# performance, obtain location-shifte confidence intervals based on bootstrap distribution
internal_validation <- data.frame(matrix(nrow = 6, ncol = 10))
rownames(internal_validation) <- c('basic_cc', 'clinical_cc', 'basic_imp', 'clinical_imp', 'basic_rep', 'clinical_rep')
colnames(internal_validation) <- c('AUC', 'AUC_l', 'AUC_u', 'intercept', 'intercept_l', 'intercept_u', 'slope', 'slope_l', 'slope_u')
# Basic_cc model
internal_validation[1,1] <- apparent_performance[1,1] - mean(boot_basic_cc$t[,1])
internal_validation[1,2] <- quantile(boot_basic_cc$t[,5], probs = 0.025) - mean(boot_basic_cc$t[,1])
internal_validation[1,3] <- quantile(boot_basic_cc$t[,5], probs = 0.975) - mean(boot_basic_cc$t[,1])
internal_validation[1,4] <- apparent_performance[4,1] - mean(boot_basic_cc$t[,3])
internal_validation[1,5] <- quantile(boot_basic_cc$t[,6], probs = 0.025) - mean(boot_basic_cc$t[,3])
internal_validation[1,6] <- quantile(boot_basic_cc$t[,6], probs = 0.975) - mean(boot_basic_cc$t[,3])
internal_validation[1,7] <- apparent_performance[7,1] - mean(boot_basic_cc$t[,4])
internal_validation[1,8] <- quantile(boot_basic_cc$t[,7], probs = 0.025) - mean(boot_basic_cc$t[,4])
internal_validation[1,9] <- quantile(boot_basic_cc$t[,7], probs = 0.975) - mean(boot_basic_cc$t[,4])
# Clinical_cc model
internal_validation[2,1] <- apparent_performance[1,2] - mean(boot_clinical_cc$t[,1])
internal_validation[2,2] <- quantile(boot_clinical_cc$t[,5], probs = 0.025) - mean(boot_clinical_cc$t[,1])
internal_validation[2,3] <- quantile(boot_clinical_cc$t[,5], probs = 0.975) - mean(boot_clinical_cc$t[,1])
internal_validation[2,4] <- apparent_performance[4,2] - mean(boot_clinical_cc$t[,3])
internal_validation[2,5] <- quantile(boot_clinical_cc$t[,6], probs = 0.025) - mean(boot_clinical_cc$t[,3])
internal_validation[2,6] <- quantile(boot_clinical_cc$t[,6], probs = 0.975) - mean(boot_clinical_cc$t[,3])
internal_validation[2,7] <- apparent_performance[7,2] - mean(boot_clinical_cc$t[,4])
internal_validation[2,8] <- quantile(boot_clinical_cc$t[,7], probs = 0.025) - mean(boot_clinical_cc$t[,4])
internal_validation[2,9] <- quantile(boot_clinical_cc$t[,7], probs = 0.975) - mean(boot_clinical_cc$t[,4])
# Basic_imp model
internal_validation[3,1] <- apparent_performance[1,3] - mean(boot_basic_imp$t[,1])
internal_validation[3,2] <- quantile(boot_basic_imp$t[,5], probs = 0.025) - mean(boot_basic_imp$t[,1])
internal_validation[3,3] <- quantile(boot_basic_imp$t[,5], probs = 0.975) - mean(boot_basic_imp$t[,1])
internal_validation[3,4] <- apparent_performance[4,3] - mean(boot_basic_imp$t[,3])
internal_validation[3,5] <- quantile(boot_basic_imp$t[,6], probs = 0.025) - mean(boot_basic_imp$t[,3])
internal_validation[3,6] <- quantile(boot_basic_imp$t[,6], probs = 0.975) - mean(boot_basic_imp$t[,3])
internal_validation[3,7] <- apparent_performance[7,3] - mean(boot_basic_imp$t[,4])
internal_validation[3,8] <- quantile(boot_basic_imp$t[,7], probs = 0.025) - mean(boot_basic_imp$t[,4])
internal_validation[3,9] <- quantile(boot_basic_imp$t[,7], probs = 0.975) - mean(boot_basic_imp$t[,4])
# Clinical_imp model
internal_validation[4,1] <- apparent_performance[1,4] - mean(boot_clinical_imp$t[,1])
internal_validation[4,2] <- quantile(boot_clinical_imp$t[,5], probs = 0.025) - mean(boot_clinical_imp$t[,1])
internal_validation[4,3] <- quantile(boot_clinical_imp$t[,5], probs = 0.975) - mean(boot_clinical_imp$t[,1])
internal_validation[4,4] <- apparent_performance[4,4] - mean(boot_clinical_imp$t[,3])
internal_validation[4,5] <- quantile(boot_clinical_imp$t[,6], probs = 0.025) - mean(boot_clinical_imp$t[,3])
internal_validation[4,6] <- quantile(boot_clinical_imp$t[,6], probs = 0.975) - mean(boot_clinical_imp$t[,3])
internal_validation[4,7] <- apparent_performance[7,4] - mean(boot_clinical_imp$t[,4])
internal_validation[4,8] <- quantile(boot_clinical_imp$t[,7], probs = 0.025) - mean(boot_clinical_imp$t[,4])
internal_validation[4,9] <- quantile(boot_clinical_imp$t[,7], probs = 0.975) - mean(boot_clinical_imp$t[,4])
# Basic_rep model
internal_validation[5,1] <- apparent_performance[1,5] - mean(boot_basic_rep$t[,1])
internal_validation[5,2] <- quantile(boot_basic_rep$t[,5], probs = 0.025) - mean(boot_basic_rep$t[,1])
internal_validation[5,3] <- quantile(boot_basic_rep$t[,5], probs = 0.975) - mean(boot_basic_rep$t[,1])
internal_validation[5,4] <- apparent_performance[4,5] - mean(boot_basic_rep$t[,3])
internal_validation[5,5] <- quantile(boot_basic_rep$t[,6], probs = 0.025) - mean(boot_basic_rep$t[,3])
internal_validation[5,6] <- quantile(boot_basic_rep$t[,6], probs = 0.975) - mean(boot_basic_rep$t[,3])
internal_validation[5,7] <- apparent_performance[7,5] - mean(boot_basic_rep$t[,4])
internal_validation[5,8] <- quantile(boot_basic_rep$t[,7], probs = 0.025) - mean(boot_basic_rep$t[,4])
internal_validation[5,9] <- quantile(boot_basic_rep$t[,7], probs = 0.975) - mean(boot_basic_rep$t[,4])
# Clinical_rep model
internal_validation[6,1] <- apparent_performance[1,6] - mean(boot_clinical_rep$t[,1])
internal_validation[6,2] <- quantile(boot_clinical_rep$t[,5], probs = 0.025) - mean(boot_clinical_rep$t[,1])
internal_validation[6,3] <- quantile(boot_clinical_rep$t[,5], probs = 0.975) - mean(boot_clinical_rep$t[,1])
internal_validation[6,4] <- apparent_performance[4,6] - mean(boot_clinical_rep$t[,3])
internal_validation[6,5] <- quantile(boot_clinical_rep$t[,6], probs = 0.025) - mean(boot_clinical_rep$t[,3])
internal_validation[6,6] <- quantile(boot_clinical_rep$t[,6], probs = 0.975) - mean(boot_clinical_rep$t[,3])
internal_validation[6,7] <- apparent_performance[7,6] - mean(boot_clinical_rep$t[,4])
internal_validation[6,8] <- quantile(boot_clinical_rep$t[,7], probs = 0.025) - mean(boot_clinical_rep$t[,4])
internal_validation[6,9] <- quantile(boot_clinical_rep$t[,7], probs = 0.975) - mean(boot_clinical_rep$t[,4])

# Save internal validation results
write.csv(internal_validation, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/internal_validation.csv')