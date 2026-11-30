#### NLP add-on prediction modelling study ####

## Load packages
library(tidyverse)
library(lubridate)
library(glmnet)
library(CalibrationCurves)
library(ggthemes)
library(rstudioapi)
options(scipen=999, digits=3)

## Set working directory, load datasets
setwd(selectDirectory())
E1 <- read.csv('ELEMENT_NLP_add-on_complete_case.csv')
E2 <- read.csv('ELEMENT_NLP_add-on_imputed.csv')
E3 <- read.csv('ELEMENT_NLP_add-on_replaced.csv')

## Create model matrices for complete case cohort (1: basic + NLP, 2: clinical + NLP)
x1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E1)[,-1]
x2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E1)[,-1]
x <- list(x1, x2)
rm(x1, x2)

## Create list to store model fits
fit_cc <- list()
fit_cc$basic <- list()
fit_cc$clinical <- list()

## Fit models using elastic net with alpha = 0.5
set.seed(123)
foldid <- lapply(x, function(X) {
  sample(rep(1:10, length.out = nrow(X)))
})
saveRDS(foldid, 'fold_assignments.rds')
for (i in 1:2) {
  fit_cc[[i]] <- cv.glmnet(x = x[[i]], # Cross-validate to find optimal lambda (hyperparameter tuning)
                        y = E1$model1_outcome,
                        data = E1,
                        family = 'binomial',
                        alpha = 0.5,
                        type.measure = 'deviance',
                        foldid = foldid[[i]],
                        trace.it = 1L)
  plot(fit_cc[[i]], main = i)
}

## Coefficients
coef_basic <- as.matrix(coef(fit_cc$basic, s = fit_cc$basic$lambda.min))
write.csv(coef_basic, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/coefficients_basic_complete_case.csv')
coef_clinical <- as.matrix(coef(fit_cc$clinical, s = fit_cc$clinical$lambda.min))
write.csv(coef_clinical, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/coefficients_clinical_complete_case.csv')
rm(coef_basic, coef_clinical)

## Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(E1), ncol = 3))
colnames(table_pred) <- c('basic_cc', 'clinical_cc', 'rin')
table_pred$model1_outcome <- E1$model1_outcome
table_pred$rin <- E1$rin

## Store predictions based on development data
for (i in 1:2) {
  table_pred[,i] <- as.numeric(predict(fit_cc[[i]], newx = x[[i]], type = 'response', s = 'lambda.min'))
}

# Create table with range of predicted risks
range_risks <- data.frame(matrix(ncol = 6, nrow = 3))
colnames(range_risks) <- c('basic_cc', 'clinical_cc', 'basic_imp', 'clinical_imp', 'basic_rep', 'clinical_rep')
rownames(range_risks) <- c('min', 'median', 'max')
range_risks[1:3, 1] <- quantile(table_pred$basic_cc, c(0, 0.5, 1))
range_risks[1:3, 2] <- quantile(table_pred$clinical_cc, c(0, 0.5, 1))
# Histogram
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = basic_cc), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_basic_cc.tiff')
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = clinical_cc), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_clinical_cc.tiff')

# Calculate model performance measures
apparent_performance <- data.frame(matrix(nrow = 10, ncol = 6))
colnames(apparent_performance) <- c('basic_cc', 'clinical_cc', 'basic_imp', 'clinical_imp', 'basic_rep', 'clinical_rep')
rownames(apparent_performance) <- c('AUC', 'AUC_l', 'AUC_u', 'intercept', 'intercept_l', 'intercept_u', 'slope', 'slope_l', 'slope_u', 'Brier')
for (i in c('basic_cc', 'clinical_cc')) {
  perf <- val.prob.ci.2(p = table_pred[[i]], y = table_pred$model1_outcome, smooth = 'rcs')
  apparent_performance[1:3, i] <- perf$Cindex
  apparent_performance[4:6, i] <- perf$Calibration$Intercept
  apparent_performance[7:9, i] <- perf$Calibration$Slope
  apparent_performance[10, i] <- perf$stats[[11]]
}
rm(perf, i)

## Create model matrices for imputed cohort (1: basic + NLP, 2: clinical + NLP)
y1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E2)[,-1]
y2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E2)[,-1]
y <- list(y1, y2)
rm(y1, y2)

## Create list to store model fits
fit_imp <- list()
fit_imp$basic <- list()
fit_imp$clinical <- list()

## Fit models using elastic net with alpha = 0.5
set.seed(123)
foldid_nlp <- lapply(y, function(X) {
  sample(rep(1:10, length.out = nrow(X)))
})
saveRDS(foldid_nlp, 'fold_assignments_nlp.rds')
for (i in 1:2) {
  fit_imp[[i]] <- cv.glmnet(x = y[[i]], # Cross-validate to find optimal lambda (hyperparameter tuning)
                        y = E2$model1_outcome,
                        data = E2,
                        family = 'binomial',
                        alpha = 0.5,
                        type.measure = 'deviance',
                        foldid = foldid_nlp[[i]],
                        trace.it = 1L)
  plot(fit_imp[[i]], main = i)
}

## Coefficients
coef_basic <- as.matrix(coef(fit_imp$basic, s = fit_imp$basic$lambda.min))
write.csv(coef_basic, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/coefficients_basic_imputed.csv')
coef_clinical <- as.matrix(coef(fit_imp$clinical, s = fit_imp$clinical$lambda.min))
write.csv(coef_clinical, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/coefficients_clinical_imputed.csv')
rm(coef_basic, coef_clinical)

## Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(E2), ncol = 3))
colnames(table_pred) <- c('basic_imp', 'clinical_imp', 'rin')
table_pred$model1_outcome <- E2$model1_outcome
table_pred$rin <- E2$rin

## Store predictions based on development data
for (i in 1:2) {
  table_pred[,i] <- as.numeric(predict(fit_imp[[i]], newx = y[[i]], type = 'response', s = 'lambda.min'))
}

# Predicted risks
range_risks[1:3, 3] <- quantile(table_pred$basic_imp, c(0, 0.5, 1))
range_risks[1:3, 4] <- quantile(table_pred$clinical_imp, c(0, 0.5, 1))
# Histogram
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = basic_imp), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_basic_imp.tiff')
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = clinical_imp), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_clinical_imp.tiff')


# Calculate model performance measures
for (i in c('basic_imp', 'clinical_imp')) {
  perf <- val.prob.ci.2(p = table_pred[[i]], y = table_pred$model1_outcome, smooth = 'rcs')
  apparent_performance[1:3, i] <- perf$Cindex
  apparent_performance[4:6, i] <- perf$Calibration$Intercept
  apparent_performance[7:9, i] <- perf$Calibration$Slope
  apparent_performance[10, i] <- perf$stats[[11]]
}
rm(perf, i)

## Create model matrices for replaced cohort (1: basic + NLP, 2: clinical + NLP)
z1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E3)[,-1]
z2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E3)[,-1]
z <- list(z1, z2)
rm(z1, z2)

## Create list to store model fits
fit_rep <- list()
fit_rep$basic <- list()
fit_rep$clinical <- list()

## Fit models using elastic net with alpha = 0.5
set.seed(123)
foldid_nlp_replaced <- lapply(z, function(X) {
  sample(rep(1:10, length.out = nrow(X)))
})
saveRDS(foldid_nlp_replaced, 'fold_assignments_nlp_replaced.rds')
for (i in 1:2) {
  fit_rep[[i]] <- cv.glmnet(x = z[[i]], # Cross-validate to find optimal lambda (hyperparameter tuning)
                            y = E3$model1_outcome,
                            data = E3,
                            family = 'binomial',
                            alpha = 0.5,
                            type.measure = 'deviance',
                            foldid = foldid_nlp_replaced[[i]],
                            trace.it = 1L)
  plot(fit_imp[[i]], main = i)
}

## Coefficients
coef_basic <- as.matrix(coef(fit_rep$basic, s = fit_rep$basic$lambda.min))
write.csv(coef_basic, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/coefficients_basic_replaced.csv')
coef_clinical <- as.matrix(coef(fit_rep$clinical, s = fit_rep$clinical$lambda.min))
write.csv(coef_clinical, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/coefficients_clinical_replaced.csv')
rm(coef_basic, coef_clinical)

## Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(E2), ncol = 3))
colnames(table_pred) <- c('basic_rep', 'clinical_rep', 'rin')
table_pred$model1_outcome <- E3$model1_outcome
table_pred$rin <- E3$rin

## Store predictions based on development data
for (i in 1:2) {
  table_pred[,i] <- as.numeric(predict(fit_rep[[i]], newx = z[[i]], type = 'response', s = 'lambda.min'))
}

# Predicted risks
range_risks[1:3, 5] <- quantile(table_pred$basic_rep, c(0, 0.5, 1))
range_risks[1:3, 6] <- quantile(table_pred$clinical_rep, c(0, 0.5, 1))
# Histogram
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = basic_rep), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_basic_rep.tiff')
ggplot(table_pred) +
  geom_histogram(mapping = aes(x = clinical_rep), colour = 'coral4', fill = 'coral3', binwidth = 0.01, center = 0) +
  xlab('Predicted risk') +
  ylab('LRTI patients (n)') +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/Predicted_risks_clinical_rep.tiff')

# Calculate model performance measures
for (i in c('basic_rep', 'clinical_rep')) {
  perf <- val.prob.ci.2(p = table_pred[[i]], y = table_pred$model1_outcome, smooth = 'rcs')
  apparent_performance[1:3, i] <- perf$Cindex
  apparent_performance[4:6, i] <- perf$Calibration$Intercept
  apparent_performance[7:9, i] <- perf$Calibration$Slope
  apparent_performance[10, i] <- perf$stats[[11]]
}
rm(perf, i)

## Store dataframes
write.csv(apparent_performance, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/apparent_performance_cc+imp+rep.csv')
write.csv(range_risks, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/range_risks_apparent.csv')
