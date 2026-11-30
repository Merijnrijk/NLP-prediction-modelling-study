## NLP add-on study script: comparing clinical to clinical+NLP model

## Load packages
library(tidyverse)
library(lubridate)
library(glmnet)
library(CalibrationCurves)
library(ggthemes)
library(splines)
library(hexbin)
options(scipen=999, digits=3)

## Load datasets
setwd('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes')
E <- read.csv('H:/Merijn/Extern cohort (JHN)/ELEMENT_PM_1/ELEMENT_PM1_dataset.csv')
E2 <- read.csv('ELEMENT_NLP_add-on_imputed.csv')
E3 <- read.csv('ELEMENT_NLP_add-on_replaced.csv')

## Some datacleaning
E$Datum_griep_vaccin_1 <- dmy(E$Datum_griep_vaccin_1)
E$Datum_griep_vaccin_2 <- dmy(E$Datum_griep_vaccin_2)
E <- E %>%
  mutate(
    coronaire_hartziekte = ifelse(ami == 1 | ang_pect == 1 | overige_chron_hartziekte == 1, 1, 0),
    cva_tia = ifelse(cva == 1 | tia == 1, 1, 0),
    le_dvt = ifelse(longemb == 1 | dvt == 1, 1, 0),
    copd_astma = ifelse(copd == 1 | astma == 1, 1, 0),
    smokstatus = ifelse(is.na(smokstatus) == T, 4, smokstatus),
    dementie = ifelse(dementie == 1 | geheug_stoorn == 1, 1, 0),
    immunosupp = ifelse(med_syst_glucocort == 1 | med_immunosupp == 1, 1, 0),
    inhalatiemed = ifelse(med_laba == 1 | med_lama == 1 | med_laba_lama == 1 | med_ics == 1 | med_ics_laba == 1 | med_ics_laba_lama == 1, 1, 0),
    influenza_vacc = ifelse(!is.na(Datum_griep_vaccin_1) == T | !is.na(Datum_griep_vaccin_2) == T, 1, 0)
  ) %>%
  mutate(
    aant_hvz = 1*diabetes+1*dec_cordis+1*coronaire_hartziekte+1*cva_tia+1*le_dvt+1*atriumfib+1*claud_intermit
  ) %>%
  mutate(
    aant_hvz = case_when(
      aant_hvz == 0 ~ 0,
      aant_hvz == 1 ~ 1,
      aant_hvz >=2 ~ 2
    ),
    aant_cont_voor_episode = ifelse(is.na(aant_cont_voor_episode) == T, 0, aant_cont_voor_episode)
  )
E$leeftijd <- as.numeric(E$leeftijd)
E <- E %>%
  mutate(
    outcome_sens = ifelse(model1_outcome_mort == 1 | (model1_outcome == 1 & ICD_J == 1), 1, 0), # Outcome for sensitivity analysis (ICD J)
    outcome_not_day0 = ifelse(model1_outcome == 1 & model1_outcome_day0 == 0, 1, 0) # All outcomes that occurred between 1-30 days
  )
table(is.na(E$frailty_index)==T & E$leeftijd>=60) # 217 (2.0%) missing values of frailty index in those >=60 years
table(is.na(E$frailty_index)==T) # 4516 missing values of frailty index
E <- E %>%
  mutate(
    frailty_index = ifelse(is.na(frailty_index) == T, 0, frailty_index) # Impute 0 for missing values
  )

## Create model matrices
x <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc), data = E)[,-1]
y <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E2)[,-1]
z <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E3)[,-1]

## Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(E), ncol = 3))
colnames(table_pred) <- c('clinical', 'clinical_imp', 'clinical_rep')
table_pred$model1_outcome <- E$model1_outcome
table_pred$rin <- E$rin
table_pred$start_icpc <- E$start_icpc

## Fit models
set.seed(123)
foldid <- lapply(x, function(X) {
  sample(rep(1:10, length.out = nrow(X)))
})
saveRDS(foldid, 'fold_assignments_comparison.rds')
fit_clinical <- cv.glmnet(x = x, # Cross-validate to find optimal lambda (hyperparameter tuning)
                          y = E$model1_outcome,
                          data = E,
                          family = 'binomial',
                          alpha = 0.5,
                          type.measure = 'deviance',
                          foldid = foldid,
                          trace.it = 1L)
fit_clinical_imp <- cv.glmnet(x = y, # Cross-validate to find optimal lambda (hyperparameter tuning)
                          y = E2$model1_outcome,
                          data = E2,
                          family = 'binomial',
                          alpha = 0.5,
                          type.measure = 'deviance',
                          foldid = foldid,
                          trace.it = 1L)
fit_clinical_rep <- cv.glmnet(x = z, # Cross-validate to find optimal lambda (hyperparameter tuning)
                          y = E3$model1_outcome,
                          data = E3,
                          family = 'binomial',
                          alpha = 0.5,
                          type.measure = 'deviance',
                          foldid = foldid,
                          trace.it = 1L)

## Store predictions
table_pred[,1] <- as.numeric(predict(fit_clinical, newx = x, type = 'response', s = 'lambda.min'))
table_pred[,2] <- as.numeric(predict(fit_clinical_imp, newx = y, type = 'response', s = 'lambda.min'))
table_pred[,3] <- as.numeric(predict(fit_clinical_rep, newx = z, type = 'response', s = 'lambda.min'))

## Plot prediction comparisons (10, 20, and 30% threshold)
ggplot(table_pred, aes(x = clinical, y = clinical_imp)) +
  stat_quantile(
    formula = y ~ splines::bs(x, df = 4),
    quantiles = c(0.05, 0.25, 0.75, 0.95),
    aes(color = factor(after_stat(quantile))),
    size = 1
  ) + scale_color_manual(
    values = c(
      '0.05' = 'indianred4',
      '0.25' = 'indianred2',
      '0.75' = 'indianred2',
      '0.95' = 'indianred4'
    ),
    labels = c(
      '0.05' = '5th',
      '0.25' = '25th',
      '0.75' = '75th',
      '0.95' = '95th'
    ),
    name = 'Percentiles'
  ) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed') +
  xlim(0, 0.75) +
  ylim(0, 0.75) +
  theme_few() +
  xlab(expression(atop('Pre-test probability', paste('(clinical model)')))) +
  ylab(expression(atop('Post-test probability', paste('(clinical model + NLP-derived predictors)'))))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_plot_imputed.tiff')
ggplot(table_pred, aes(x = clinical, y = clinical_rep)) +
  stat_quantile(
    formula = y ~ splines::bs(x, df = 4),
    quantiles = c(0.05, 0.25, 0.75, 0.95),
    aes(color = factor(after_stat(quantile))),
    size = 1
  ) + scale_color_manual(
    values = c(
      '0.05' = 'indianred4',
      '0.25' = 'indianred2',
      '0.75' = 'indianred2',
      '0.95' = 'indianred4'
    ),
    labels = c(
      '0.05' = '5th',
      '0.25' = '25th',
      '0.75' = '75th',
      '0.95' = '95th'
    ),
    name = 'Percentiles'
  ) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed') +
  xlim(0, 0.75) +
  ylim(0, 0.75) +
  theme_few() +
  xlab(expression(atop('Pre-test probability', paste('(clinical model)')))) +
  ylab(expression(atop('Post-test probability', paste('(clinical model + NLP-derived predictors)'))))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_plot_replaced.tiff')

## Plot pre- and post-test difference for baseline characteristics
# Prepare
table_pred <- table_pred %>%
  mutate(
    imp_diff = clinical_imp - clinical,
    rep_diff = clinical_rep - clinical
  )
E_extra <- subset(E, select = c(rin, leeftijd, geslacht))
table_pred <- left_join(table_pred, E_extra, by = 'rin')
rm(E_extra)
summary <- table_pred %>%
  group_by(leeftijd) %>%
  summarise(
    mean_imp_diff = mean(imp_diff),
    mean_rep_diff = mean(rep_diff))
# Plots voor imputed
ggplot(summary, aes(x = leeftijd, y = mean_imp_diff)) +
  geom_smooth() +
  geom_point() +
  geom_abline(intercept = 0, slope = 0, colour = 'red') +
  theme_few() +
  xlab('Age (years)') +
  ylab(expression(atop('Mean difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_mean_age_imp.tiff')
ggplot(table_pred, aes(x = leeftijd, y = imp_diff)) +
  stat_quantile(
    formula = y ~ splines::bs(x, df = 4),
    quantiles = c(0.05, 0.25, 0.75, 0.95),
    aes(color = factor(after_stat(quantile))),
    size = 1
  ) + scale_color_manual(
    values = c(
      '0.05' = 'indianred4',
      '0.25' = 'indianred2',
      '0.75' = 'indianred2',
      '0.95' = 'indianred4'
    ),
    labels = c(
      '0.05' = '5th',
      '0.25' = '25th',
      '0.75' = '75th',
      '0.95' = '95th'
    ),
    name = 'Percentiles'
  ) +
  geom_abline(intercept = 0, slope = 0, colour = 'black', linetype = 'dashed') +
  theme_few() +
  xlab('Age (years)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_age_imp.tiff')
ggplot(table_pred, aes(y = imp_diff)) +
  geom_histogram(fill = 'indianred2', colour = 'black') +
  facet_wrap(~geslacht) +
  theme_few() +
  xlab('Count (n)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_sex_imp.tiff')
ggplot(table_pred, aes(y = imp_diff)) +
  geom_histogram(fill = 'indianred2', colour = 'black') +
  facet_wrap(~start_icpc) +
  theme_few() +
  xlab('Count (n)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_icpc_imp.tiff')
# Plots voor replaced
ggplot(summary, aes(x = leeftijd, y = mean_rep_diff)) +
  geom_smooth() +
  geom_point() +
  geom_abline(intercept = 0, slope = 0, colour = 'red') +
  theme_few() +
  xlab('Age (years)') +
  ylab(expression(atop('Mean difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_mean_age_rep.tiff')
ggplot(table_pred, aes(x = leeftijd, y = rep_diff)) +
  stat_quantile(
    formula = y ~ splines::bs(x, df = 4),
    quantiles = c(0.05, 0.25, 0.75, 0.95),
    aes(color = factor(after_stat(quantile))),
    size = 1
  ) + scale_color_manual(
    values = c(
      '0.05' = 'indianred4',
      '0.25' = 'indianred2',
      '0.75' = 'indianred2',
      '0.95' = 'indianred4'
    ),
    labels = c(
      '0.05' = '5th',
      '0.25' = '25th',
      '0.75' = '75th',
      '0.95' = '95th'
    ),
    name = 'Percentiles'
  ) +
  geom_abline(intercept = 0, slope = 0, colour = 'black', linetype = 'dashed') +
  theme_few() +
  xlab('Age (years)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_age_rep.tiff')
ggplot(table_pred, aes(y = rep_diff)) +
  geom_histogram(fill = 'cadetblue4', colour = 'black') +
  facet_wrap(~geslacht) +
  theme_few() +
  xlab('Count (n)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_sex_rep.tiff')
ggplot(table_pred, aes(y = rep_diff)) +
  geom_histogram(fill = 'cadetblue4', colour = 'black') +
  facet_wrap(~start_icpc) +
  theme_few() +
  xlab('Count (n)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_icpc_rep.tiff')

####################################################
## Difference seems more pronounced in pneumonia? ## > See next script
####################################################



################################
## External validation cohort ##
################################

# Load data (only imputed)
anha <- read.csv('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Bronbestanden/External_validation_ cohort.csv')
A_NLP <- read.csv('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_imputed_ANHA.csv')

## Some last datacleaning
anha$start_epi <- ymd(anha$start_epi)
anha <- anha %>%
  rename(
    geslacht = geslachtx,
    leeftijd = leeftijd_epi
  ) %>%
  mutate(
    Chron_med_Antidepressiva = ifelse(Chron_med_Antidepressiva == '', NA, Chron_med_Antidepressiva),
    Voor_epi_AB_J01_ALG = ifelse(Voor_epi_AB_J01_ALG == '', NA, Voor_epi_AB_J01_ALG)
  ) %>%
  mutate(
    ab_alg_voor_epi = ifelse(!is.na(Voor_epi_AB_J01_ALG) == T, 1, 0),
    med_antidepr = ifelse(!is.na(Chron_med_Antidepressiva) == T, 1, 0),
    opname_1j = ifelse(!is.na(opname_1j), opname_1j, 0),
    influenza_vacc = ifelse(!is.na(influenza_vacc), influenza_vacc, 0),
    frailty_index = ifelse(is.na(frailty_index) == T, 0, frailty_index),
    smokstatus = case_when(
      smokstatus == 1 ~ 1,
      smokstatus == 2 ~ 2,
      smokstatus == 3 ~ 3,
      TRUE ~ 4
    ),
    aant_cont_voor_episode = ifelse(is.na(aant_cont_voor_episode) == T, 0, aant_cont_voor_episode),
    jaar = year(start_epi),
    outcome_hosp = ifelse(!is.na(opnamedatum) == T, 1, 0),
    outcome_mort = ifelse(!is.na(ovldat) == T, 1, 0)
  )
A <- anha
rm(anha)

# Create model matrices
a1 <- model.matrix(outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc), data = A)[,-1]
a2 <- model.matrix(outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + chills + factor(ill_appearance) + factor(crackles) + factor(sputum), data = A_NLP)[,-1]

# Create table to store predictions
## Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(A), ncol = 2))
colnames(table_pred) <- c('clinical', 'clinical_imp')
table_pred$outcome <- A$outcome
table_pred$rin <- A$rin
table_pred$start_icpc <- A$start_icpc

## Adjust chills for validation data (no 'not reported values')
A_NLP$chills <- factor(A_NLP$chills, levels = c(0, 1, 2))

## Store predictions
table_pred[,1] <- as.numeric(predict(fit_clinical, newx = a1, type = 'response', s = 'lambda.min'))
table_pred[,2] <- as.numeric(predict(fit_clinical_imp, newx = a2, type = 'response', s = 'lambda.min'))

## Plot prediction comparisons (10, 20, and 30% threshold)
ggplot(table_pred, aes(x = clinical, y = clinical_imp)) +
  stat_quantile(
    formula = y ~ splines::bs(x, df = 4),
    quantiles = c(0.05, 0.25, 0.75, 0.95),
    aes(color = factor(after_stat(quantile))),
    size = 1
  ) + scale_color_manual(
    values = c(
      '0.05' = 'indianred4',
      '0.25' = 'indianred2',
      '0.75' = 'indianred2',
      '0.95' = 'indianred4'
    ),
    labels = c(
      '0.05' = '5th',
      '0.25' = '25th',
      '0.75' = '75th',
      '0.95' = '95th'
    ),
    name = 'Percentiles'
  ) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed') +
  xlim(0, 0.75) +
  ylim(0, 0.75) +
  theme_few() +
  xlab(expression(atop('Pre-test probability', paste('(clinical model)')))) +
  ylab(expression(atop('Post-test probability', paste('(clinical model + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_plot_imputed_external.tiff')

## Plot pre- and post-test difference for baseline characteristics
# Prepare
table_pred <- table_pred %>%
  mutate(
    imp_diff = clinical_imp - clinical
  )
A_extra <- subset(A, select = c(rin, leeftijd, geslacht))
table_pred <- left_join(table_pred, A_extra, by = 'rin')
rm(A_extra)
summary <- table_pred %>%
  group_by(leeftijd) %>%
  summarise(
    mean_imp_diff = mean(imp_diff))
# Plots voor imputed
ggplot(summary, aes(x = leeftijd, y = mean_imp_diff)) +
  geom_smooth() +
  geom_point() +
  geom_abline(intercept = 0, slope = 0, colour = 'red') +
  theme_few() +
  xlab('Age (years)') +
  ylab(expression(atop('Mean difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_mean_age_imp_external.tiff')
ggplot(table_pred, aes(x = leeftijd, y = imp_diff)) +
  stat_quantile(
    formula = y ~ splines::bs(x, df = 4),
    quantiles = c(0.05, 0.25, 0.75, 0.95),
    aes(color = factor(after_stat(quantile))),
    size = 1
  ) + scale_color_manual(
    values = c(
      '0.05' = 'indianred4',
      '0.25' = 'indianred2',
      '0.75' = 'indianred2',
      '0.95' = 'indianred4'
    ),
    labels = c(
      '0.05' = '5th',
      '0.25' = '25th',
      '0.75' = '75th',
      '0.95' = '95th'
    ),
    name = 'Percentiles'
  ) +
  geom_abline(intercept = 0, slope = 0, colour = 'black', linetype = 'dashed') +
  theme_few() +
  xlab('Age (years)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_age_imp_external.tiff')
ggplot(table_pred, aes(y = imp_diff)) +
  geom_histogram(fill = 'indianred2', colour = 'black') +
  facet_wrap(~geslacht) +
  theme_few() +
  xlab('Count (n)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_sex_imp_external.tiff')
ggplot(table_pred, aes(y = imp_diff)) +
  geom_histogram(fill = 'indianred2', colour = 'black') +
  facet_wrap(~start_icpc) +
  theme_few() +
  xlab('Count (n)') +
  ylab(expression(atop('Difference in pre- and post-test probability', paste('(clinical model vs. clinical + NLP-derived predictors)')))) +
  theme(axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)))
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/comparison_icpc_imp_external.tiff')
