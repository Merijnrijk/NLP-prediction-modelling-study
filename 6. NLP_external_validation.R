#### NLP add-on: external validation ####

## Load packages
library(tidyverse)
library(lubridate)
library(glmnet)
library(CalibrationCurves)
library(ggthemes)
options(scipen=999, digits=3)

## Load data
E1 <- read.csv('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_imputed.csv')
E2 <- read.csv('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_replaced.csv')
A1 <- read.csv('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_imputed_ANHA.csv')
A2 <- read.csv('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_replaced_ANHA.csv')

## Create models matrices for models based on development imputed datasets
x1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht), data = E1)[,-1]
x2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E1)[,-1]
x3 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc), data = E1)[,-1]
x4 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E1)[,-1]
x <- list(x1, x2, x3, x4)
rm(x1, x2, x3, x4)

## Create list to store model fits
fit <- list()
fit$basic <- list()
fit$basic_imp <- list()
fit$clinical <- list()
fit$clinical_imp <- list()

## Fit models using elastic net with alpha = 0.5
for (i in 1:4) {
  fit[[i]] <- cv.glmnet(x = x[[i]], # Cross-validate to find optimal lambda (hyperparameter tuning)
                           y = E1$model1_outcome,
                           data = E1,
                           family = 'binomial',
                           alpha = 0.5,
                           type.measure = 'deviance',
                           nfolds = 10,
                           trace.it = 1L)
  plot(fit[[i]], main = i)
}

## Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(A1), ncol = 5))
colnames(table_pred) <- c('basic', 'basic_imp', 'clinical', 'clinical_imp', 'rin')
A1 <- A1 %>%
  rename(
    model1_outcome = outcome,
    opname_1j_voor_episode = opname_1j
  )
table_pred$model1_outcome <- A1$model1_outcome
table_pred$rin <- A1$rin

## Adjust chills for validation data (no 'not reported values')
E1$chills <- factor(E1$chills)
A1$chills <- factor(A1$chills, levels = c(0, 1, 2))

## Store predictions from external validation dataset
y1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht), data = A1)[,-1]
y2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + chills + factor(ill_appearance) + factor(crackles) + factor(sputum), data = A1)[,-1]
y3 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc), data = A1)[,-1]
y4 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + chills + factor(ill_appearance) + factor(crackles) + factor(sputum), data = A1)[,-1]
y <- list(y1, y2, y3, y4)
rm(y1, y2, y3, y4)
for (i in 1:4) {
  table_pred[,i] <- as.numeric(predict(fit[[i]], newx = y[[i]], type = 'response', s = 'lambda.min'))
}

# Create table with range of predicted risks
range_risks <- data.frame(matrix(ncol = 4, nrow = 3))
colnames(range_risks) <- c('basic_imp', 'clinical_imp', 'basic_rep', 'clinical_rep')
rownames(range_risks) <- c('min', 'median', 'max')
range_risks[1:3, 1] <- quantile(table_pred$basic_imp, c(0, 0.5, 1))
range_risks[1:3, 2] <- quantile(table_pred$clinical_imp, c(0, 0.5, 1))
# Histogram
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = basic_imp), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  xlim(0, 0.65) +
  ylim(0, 900) +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_basic_imp_external.tiff')
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = clinical_imp), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  xlim(0, 0.65) +
  ylim(0, 900) +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_clinical_imp_external.tiff')

# Calculate model performance measures
ext_val <- data.frame(matrix(nrow = 10, ncol = 4))
colnames(ext_val) <- c('basic_imp', 'clinical_imp', 'basic_rep', 'clinical_rep')
rownames(ext_val) <- c('AUC', 'AUC_l', 'AUC_u', 'intercept', 'intercept_l', 'intercept_u', 'slope', 'slope_l', 'slope_u', 'Brier')
for (i in c('basic_imp', 'clinical_imp')) {
  perf <- val.prob.ci.2(p = table_pred[[i]], y = table_pred$model1_outcome, smooth = 'rcs')
  ext_val[1:3, i] <- perf$Cindex
  ext_val[4:6, i] <- perf$Calibration$Intercept
  ext_val[7:9, i] <- perf$Calibration$Slope
  ext_val[10, i] <- perf$stats[[11]]
}
rm(perf, i)
# For calibration plots
val.prob.ci.2(p = table_pred$basic, y = table_pred$model1_outcome, xlim = c(0, 1), ylim = c(0, 1), line.bins = 0.93, dist.label = 0.02, dist.label2 = 0.03, legendloc = F, dostats = T, statloc = c(0.68, 0.15), smooth = 'rcs', lwd.smooth = 2, xlab = 'Estimated probability')
val.prob.ci.2(p = table_pred$basic_imp, y = table_pred$model1_outcome, xlim = c(0, 1), ylim = c(0, 1), line.bins = 0.93, dist.label = 0.02, dist.label2 = 0.03, legendloc = F, dostats = T, statloc = c(0.68, 0.15), smooth = 'rcs', lwd.smooth = 2, xlab = 'Estimated probability')
val.prob.ci.2(p = table_pred$clinical, y = table_pred$model1_outcome, xlim = c(0, 1), ylim = c(0, 1), line.bins = 0.93, dist.label = 0.02, dist.label2 = 0.03, legendloc = F, dostats = T, statloc = c(0.68, 0.15), smooth = 'rcs', lwd.smooth = 2, xlab = 'Estimated probability')
val.prob.ci.2(p = table_pred$clinical_imp, y = table_pred$model1_outcome, xlim = c(0, 1), ylim = c(0, 1), line.bins = 0.93, dist.label = 0.02, dist.label2 = 0.03, legendloc = F, dostats = T, statloc = c(0.68, 0.15), smooth = 'rcs', lwd.smooth = 2, xlab = 'Estimated probability')

## Create model matrices for replaced datasets
x1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E2)[,-1]
x2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E2)[,-1]
x <- list(x1, x2)
rm(x1, x2)
y1 <- model.matrix(outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = A2)[,-1]
y2 <- model.matrix(outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = A2)[,-1]
y <- list(y1, y2)
rm(y1, y2)

## Create list to store model fits
fit_rep <- list()
fit_rep$basic <- list()
fit_rep$clinical <- list()

## Fit models using elastic net with alpha = 0.5
for (i in 1:2) {
  fit_rep[[i]] <- cv.glmnet(x = x[[i]], # Cross-validate to find optimal lambda (hyperparameter tuning)
                            y = E2$model1_outcome,
                            data = E2,
                            family = 'binomial',
                            alpha = 0.5,
                            type.measure = 'deviance',
                            nfolds = 10,
                            trace.it = 1L)
  plot(fit_rep[[i]], main = i)
}

## Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(A2), ncol = 3))
colnames(table_pred) <- c('basic_rep', 'clinical_rep', 'rin')
A2 <- A2 %>%
  rename(
    model1_outcome = outcome,
    opname_1j_voor_episode = opname_1j
  )
table_pred$model1_outcome <- A2$model1_outcome
table_pred$rin <- A2$rin

## Store predictions based on development data
for (i in 1:2) {
  table_pred[,i] <- as.numeric(predict(fit_rep[[i]], newx = y[[i]], type = 'response', s = 'lambda.min'))
}

# range of predicted risks
range_risks[1:3, 3] <- quantile(table_pred$basic_rep, c(0, 0.5, 1))
range_risks[1:3, 4] <- quantile(table_pred$clinical_rep, c(0, 0.5, 1))
# Histogram
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = basic_rep), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_basic_rep_external.tiff')
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = clinical_rep), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_clinical_rep_external.tiff')

# Calculate model performance measures
for (i in c('basic_rep', 'clinical_rep')) {
  perf <- val.prob.ci.2(p = table_pred[[i]], y = table_pred$model1_outcome, smooth = 'rcs')
  ext_val[1:3, i] <- perf$Cindex
  ext_val[4:6, i] <- perf$Calibration$Intercept
  ext_val[7:9, i] <- perf$Calibration$Slope
  ext_val[10, i] <- perf$stats[[11]]
}
rm(perf, i)

# Save tables
write.csv(range_risks, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/range_risks_external_validation.csv')
write.csv(ext_val, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/external_validation.csv')
