## NLP add-on decision curve analysis
## For now only for imputed dataset

# Loading packages
library(tidyverse)
library(dcurves)
library(glmnet)
library(ggthemes)

#########################
## Development dataset ##
#########################

# Loading data
setwd('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes')
E <- read.csv('ELEMENT_NLP_add-on_imputed.csv')

# Create model matrices
x1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht), data = E)[,-1]
x2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E)[,-1]
x3 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc), data = E)[,-1]
x4 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + factor(chills) + factor(ill_appearance) + factor(crackles) + factor(sputum), data = E)[,-1]
x <- list(x1, x2, x3, x4)
rm(x1, x2, x3, x4)

# Create list to store model fits
fit <- list()
fit$basic <- list()
fit$basic_nlp <- list()
fit$clinical <- list()
fit$clinical_nlp <- list()

# Fit models using elastic net with alpha = 0.5
set.seed(123)
foldid_dca <- lapply(x, function(X) {
  sample(rep(1:10, length.out = nrow(X)))
})
saveRDS(foldid_dca, 'fold_assignments_dca.rds')
for (i in 1:4) {
  fit[[i]] <- cv.glmnet(x = x[[i]], # Cross-validate to find optimal lambda (hyperparameter tuning)
                           y = E$model1_outcome,
                           data = E,
                           family = 'binomial',
                           alpha = 0.5,
                           type.measure = 'deviance',
                           foldid = foldid_dca[[i]],
                           trace.it = 1L)
  plot(fit[[i]], main = i)
}

# Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(E), ncol = 5))
colnames(table_pred) <- c('basic', 'basic_nlp', 'clinical', 'clinical_nlp', 'rin')
table_pred$model1_outcome <- E$model1_outcome
table_pred$rin <- E$rin

# Store predictions based on development data
for (i in 1:4) {
  table_pred[,i] <- as.numeric(predict(fit[[i]], newx = x[[i]], type = 'response', s = 'lambda.min'))
}

# Decision curve analysis
dcurves::dca(
    formula = model1_outcome ~ clinical + clinical_nlp,
    data = table_pred,
    thresholds = seq(0, 0.5, 0.01),
    label = list(clinical = 'Full model', clinical_nlp = 'Full model + NLP')
    ) |>
  as_tibble() |>
  filter(!is.na(net_benefit)) |>
  ggplot(aes(
    x = threshold,
    y = net_benefit,
    color = label,
    linetype = label,
    size = label
  )) +
  geom_line() +
  xlim(0, 0.5) +
  scale_y_continuous(
    breaks = seq(-0.02, 0.08, 0.02),
    limits = c(-0.02, 0.08)) +
  scale_color_manual(values = c('coral3', 'chartreuse4', 'sienna1', 'cadetblue4')) +
  scale_linetype_manual(values = c('solid', 'solid', 'solid', 'solid')) +
  scale_size_manual(values = c(1, 1, 1, 1)) +
  labs(
    x = 'Threshold probability',
    y = 'Net benefit',
    color = '',
    linetype = '',
    size = ''
  ) +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/DCA_clinical_development.tiff')

# Decision curve analysis for basic model
dcurves::dca(
  formula = model1_outcome ~ basic + basic_nlp,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(basic = 'Basic model', basic_nlp = 'Basic model + NLP')
) |>
  as_tibble() |>
  filter(!is.na(net_benefit)) |>
  ggplot(aes(
    x = threshold,
    y = net_benefit,
    color = label,
    linetype = label,
    size = label
  )) +
  geom_line() +
  xlim(0, 0.5) +
  scale_y_continuous(
    breaks = seq(-0.02, 0.08, 0.02),
    limits = c(-0.02, 0.08)) +
  scale_color_manual(values = c('coral3', 'chartreuse4', 'sienna1', 'cadetblue4')) +
  scale_linetype_manual(values = c('solid', 'solid', 'solid', 'solid')) +
  scale_size_manual(values = c(1, 1, 1, 1)) +
  labs(
    x = 'Threshold probability',
    y = 'Net benefit',
    color = '',
    linetype = '',
    size = ''
  ) +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/DCA_basic_development.tiff')

#########################
## External validation ##
#########################

# Loading data
A <- read.csv('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_imputed_ANHA.csv')
A <- A %>%
  rename(
    model1_outcome = outcome,
    opname_1j_voor_episode = opname_1j
  ) 
A$chills <- factor(A$chills, levels = c(0, 1, 2))

# Create new model matrices
y1 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht), data = A)[,-1]
y2 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + chills + factor(ill_appearance) + factor(crackles) + factor(sputum), data = A)[,-1]
y3 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc), data = A)[,-1]
y4 <- model.matrix(model1_outcome ~ leeftijd*factor(geslacht) + factor(aant_hvz) + opname_1j_voor_episode + pneumonie + malign_excl_huid + copd_astma + dementie + influenza_vacc + immunosupp + inhalatiemed + ab_alg_voor_epi + med_antidepr + factor(start_icpc) + factor(dyspnoea) + factor(fever) + factor(cough) + factor(confusion) + factor(chest_pain) + chills + factor(ill_appearance) + factor(crackles) + factor(sputum), data = A)[,-1]
y <- list(y1, y2, y3, y4)
rm(y1, y2, y3, y4)

# Create table to store predictions
table_pred <- data.frame(matrix(nrow = nrow(A), ncol = 5))
colnames(table_pred) <- c('basic', 'basic_nlp', 'clinical', 'clinical_nlp', 'rin')
table_pred$model1_outcome <- A$model1_outcome
table_pred$rin <- A$rin

# Store predictions based on development data
for (i in 1:4) {
  table_pred[,i] <- as.numeric(predict(fit[[i]], newx = y[[i]], type = 'response', s = 'lambda.min'))
}

# Decision curve analysis: clinical only (prediction study)
dcurves::dca(
  formula = model1_outcome ~ clinical,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(clinical = 'Full model')
) |>
  as_tibble() |>
  filter(!is.na(net_benefit)) |>
  ggplot(aes(
    x = threshold,
    y = net_benefit,
    color = label,
    linetype = label,
    size = label
  )) +
  geom_line() +
  xlim(0, 0.5) +
  scale_y_continuous(
    breaks = seq(-0.02, 0.08, 0.02),
    limits = c(-0.02, 0.08)) +
  scale_color_manual(values = c('coral3', 'chartreuse4', 'cadetblue4')) +
  scale_linetype_manual(values = c('solid', 'solid', 'solid')) +
  scale_size_manual(values = c(1, 1, 1)) +
  labs(
    x = 'Threshold probability',
    y = 'Net benefit',
    color = '',
    linetype = '',
    size = ''
  ) +
  theme_few()
dca_model <- dca(
  formula = model1_outcome ~ clinical,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(clinical = 'Full model')
)
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/DCA_clinical.tiff')

# Decision curve analysis: clinical and clinical+NLP
dcurves::dca(
  formula = model1_outcome ~ clinical + clinical_nlp,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(clinical = 'Full model', clinical_nlp = 'Full model + NLP')
) |>
  as_tibble() |>
  filter(!is.na(net_benefit)) |>
  ggplot(aes(
    x = threshold,
    y = net_benefit,
    color = label,
    linetype = label,
    size = label
  )) +
  geom_line() +
  xlim(0, 0.5) +
  scale_y_continuous(
    breaks = seq(-0.02, 0.08, 0.02),
    limits = c(-0.02, 0.08)) +
  scale_color_manual(values = c('coral3', 'chartreuse4', 'sienna1', 'cadetblue4')) +
  scale_linetype_manual(values = c('solid', 'solid', 'solid', 'solid')) +
  scale_size_manual(values = c(1, 1, 1, 1)) +
  labs(
    x = 'Threshold probability',
    y = 'Net benefit',
    color = '',
    linetype = '',
    size = ''
  ) +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/DCA_clinical_external_validation.tiff')
# Additional data for clinical interpretation of DCA based on risk thresholds 10%-20%-30%-40%-50%
# Clinical model
# Proportion of patients labelled as high-risk
sum(table_pred$clinical>=0.10)/6284
sum(table_pred$clinical>=0.20)/6284
sum(table_pred$clinical>=0.30)/6284
sum(table_pred$clinical>=0.40)/6284
sum(table_pred$clinical>=0.50)/6284
# Proportion of true positives
sum(table_pred$clinical>=0.10 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical>=0.20 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical>=0.30 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical>=0.40 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical>=0.50 & table_pred$model1_outcome == 1)/6284
# Proportion of false positives
sum(table_pred$clinical>=0.10 & table_pred$model1_outcome == 0)/6284
sum(table_pred$clinical>=0.20 & table_pred$model1_outcome == 0)/6284
sum(table_pred$clinical>=0.30 & table_pred$model1_outcome == 0)/6284
sum(table_pred$clinical>=0.40 & table_pred$model1_outcome == 0)/6284
sum(table_pred$clinical>=0.50 & table_pred$model1_outcome == 0)/6284
# Proportion of false negatives
sum(table_pred$clinical<0.10 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical<0.20 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical<0.30 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical<0.40 & table_pred$model1_outcome == 1)/6284
sum(table_pred$clinical<0.50 & table_pred$model1_outcome == 1)/6284
# Net benefit at given thresholds for clinical model, treat all, and treat none
dca2 <- dcurves::dca( # create DCA object that is not a ggplot object
  formula = model1_outcome ~ clinical,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(clinical = 'Full model')
)
  net_benefit_table_clinical <- dca2 %>%
    as_tibble() %>%
    filter(threshold %in% c(0.1, 0.2, 0.3, 0.4, 0.5)) %>%
    select(variable, threshold, net_benefit) %>%
    pivot_wider(
      id_cols = threshold,
      names_from = variable,
      values_from = net_benefit
    )
  # Clinical + NLP model
  # Proportion of patients labelled as high-risk
  sum(table_pred$clinical_nlp>=0.10)/6284
  sum(table_pred$clinical_nlp>=0.20)/6284
  sum(table_pred$clinical_nlp>=0.30)/6284
  sum(table_pred$clinical_nlp>=0.40)/6284
  sum(table_pred$clinical_nlp>=0.50)/6284
  # Proportion of true positives
  sum(table_pred$clinical_nlp>=0.10 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp>=0.20 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp>=0.30 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp>=0.40 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp>=0.50 & table_pred$model1_outcome == 1)/6284
  # Proportion of false positives
  sum(table_pred$clinical_nlp>=0.10 & table_pred$model1_outcome == 0)/6284
  sum(table_pred$clinical_nlp>=0.20 & table_pred$model1_outcome == 0)/6284
  sum(table_pred$clinical_nlp>=0.30 & table_pred$model1_outcome == 0)/6284
  sum(table_pred$clinical_nlp>=0.40 & table_pred$model1_outcome == 0)/6284
  sum(table_pred$clinical_nlp>=0.50 & table_pred$model1_outcome == 0)/6284
  # Proportion of false negatives
  sum(table_pred$clinical_nlp<0.10 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp<0.20 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp<0.30 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp<0.40 & table_pred$model1_outcome == 1)/6284
  sum(table_pred$clinical_nlp<0.50 & table_pred$model1_outcome == 1)/6284
  # Net benefit at given thresholds for clinical model, treat all, and treat none
  dca2 <- dcurves::dca( # create DCA object that is not a ggplot object
    formula = model1_outcome ~ clinical_nlp,
    data = table_pred,
    thresholds = seq(0, 0.5, 0.01),
    label = list(clinical_nlp = 'Full model + NLP')
  )
  net_benefit_table_clinical_nlp <- dca2 %>%
    as_tibble() %>%
    filter(threshold %in% c(0.1, 0.2, 0.3, 0.4, 0.5)) %>%
    select(variable, threshold, net_benefit) %>%
    pivot_wider(
      id_cols = threshold,
      names_from = variable,
      values_from = net_benefit
    )

# Decision curve analysis for basic model
dcurves::dca(
  formula = model1_outcome ~ basic + basic_nlp,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(basic = 'Basic model', basic_nlp = 'Basic model + NLP')
) |>
  as_tibble() |>
  filter(!is.na(net_benefit)) |>
  ggplot(aes(
    x = threshold,
    y = net_benefit,
    color = label,
    linetype = label,
    size = label
  )) +
  geom_line() +
  xlim(0, 0.5) +
  scale_y_continuous(
    breaks = seq(-0.02, 0.08, 0.02),
    limits = c(-0.02, 0.08)) +
  scale_color_manual(values = c('coral3', 'chartreuse4', 'sienna1', 'cadetblue4')) +
  scale_linetype_manual(values = c('solid', 'solid', 'solid', 'solid')) +
  scale_size_manual(values = c(1, 1, 1, 1)) +
  labs(
    x = 'Threshold probability',
    y = 'Net benefit',
    color = '',
    linetype = '',
    size = ''
  ) +
  theme_few()
ggsave('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Export R/DCA_basic_external_validation.tiff')
# Additional data for clinical interpretation of DCA based on risk thresholds 10%-20%-30%-40%-50%
# Basic model
# Proportion of patients labelled as high-risk
sum(table_pred$basic>=0.10)/6284
sum(table_pred$basic>=0.20)/6284
sum(table_pred$basic>=0.30)/6284
sum(table_pred$basic>=0.40)/6284
sum(table_pred$basic>=0.50)/6284
# Proportion of true positives
sum(table_pred$basic>=0.10 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic>=0.20 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic>=0.30 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic>=0.40 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic>=0.50 & table_pred$model1_outcome == 1)/6284
# Proportion of false positives
sum(table_pred$basic>=0.10 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic>=0.20 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic>=0.30 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic>=0.40 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic>=0.50 & table_pred$model1_outcome == 0)/6284
# Proportion of false negatives
sum(table_pred$basic<0.10 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic<0.20 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic<0.30 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic<0.40 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic<0.50 & table_pred$model1_outcome == 1)/6284
# Net benefit at given thresholds for clinical model, treat all, and treat none
dca2 <- dcurves::dca( # create DCA object that is not a ggplot object
  formula = model1_outcome ~ basic,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(basic = 'basic model')
)
net_benefit_table_basic <- dca2 %>%
  as_tibble() %>%
  filter(threshold %in% c(0.1, 0.2, 0.3, 0.4, 0.5)) %>%
  select(variable, threshold, net_benefit) %>%
  pivot_wider(
    id_cols = threshold,
    names_from = variable,
    values_from = net_benefit
  )
# Basic + NLP model
# Proportion of patients labelled as high-risk
sum(table_pred$basic_nlp>=0.10)/6284
sum(table_pred$basic_nlp>=0.20)/6284
sum(table_pred$basic_nlp>=0.30)/6284
sum(table_pred$basic_nlp>=0.40)/6284
sum(table_pred$basic_nlp>=0.50)/6284
# Proportion of true positives
sum(table_pred$basic_nlp>=0.10 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp>=0.20 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp>=0.30 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp>=0.40 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp>=0.50 & table_pred$model1_outcome == 1)/6284
# Proportion of false positives
sum(table_pred$basic_nlp>=0.10 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic_nlp>=0.20 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic_nlp>=0.30 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic_nlp>=0.40 & table_pred$model1_outcome == 0)/6284
sum(table_pred$basic_nlp>=0.50 & table_pred$model1_outcome == 0)/6284
# Proportion of false negatives
sum(table_pred$basic_nlp<0.10 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp<0.20 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp<0.30 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp<0.40 & table_pred$model1_outcome == 1)/6284
sum(table_pred$basic_nlp<0.50 & table_pred$model1_outcome == 1)/6284
# Net benefit at given thresholds for clinical model, treat all, and treat none
dca2 <- dcurves::dca( # create DCA object that is not a ggplot object
  formula = model1_outcome ~ basic_nlp,
  data = table_pred,
  thresholds = seq(0, 0.5, 0.01),
  label = list(basic_nlp = 'basic + NLP')
)
net_benefit_table_basic_nlp <- dca2 %>%
  as_tibble() %>%
  filter(threshold %in% c(0.1, 0.2, 0.3, 0.4, 0.5)) %>%
  select(variable, threshold, net_benefit) %>%
  pivot_wider(
    id_cols = threshold,
    names_from = variable,
    values_from = net_benefit
  )
