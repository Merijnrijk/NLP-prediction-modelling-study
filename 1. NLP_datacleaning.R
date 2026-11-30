## NLP add-on study: datacleaning ##

## Load packages
library(tidyverse)
library(haven)

## Load dataframes
setwd('H:/Merijn/Extern cohort (JHN)/NLP add-on study/Bronbestanden')
E <- read.csv('ELEMENT_PM1_dataset.csv')
A <- read.csv('External_validation_ cohort.csv')
NLP <- read_sav('9199_UMCU_ELEMENT_CBSJHN_aanvulling_20250904_1_ttpCBKV1.sav')
NLP_A <- read_sav('9199_UMCU_ELEMENT_CBSANHA_aanvulling_20251008_1_ttpCBKV1.sav')

## >> DEVELOPMENT DATASET

## Clean cohort dataframe
# create candidate predictors comprising multiple variables
E$Datum_griep_vaccin_1 <- dmy(E$Datum_griep_vaccin_1)
E$Datum_griep_vaccin_2 <- dmy(E$Datum_griep_vaccin_2)
E$indexdate <- ymd(E$indexdate)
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

## Clean NLP extra data
NLP <- NLP %>%
  rename(
    rin = RINPersoon,
    indexdate = start_epi,
    geslacht = geslachtx,
    dyspnoea = Dyspnoe_NLP,
    fever = Koorts_NLP,
    cough = Hoesten_NLP,
    confusion = Verwardheid_NLP,
    chest_pain = Pijn_Borst_NLP,
    chills = Rillingen_NLP,
    ill_appearance = Zieke_Indruk_NLP,
    crackles = Crepitaties_NLP,
    sputum = Sputum_NLP
  ) %>%
  filter(!is.na(rin)) %>%
  subset(select = c(rin, leeftijd, indexdate, start_icpc, geslacht, dyspnoea, fever, cough, confusion, chest_pain, chills, ill_appearance, crackles, sputum))
NLP$indexdate <- dmy(NLP$indexdate)
NLP <- filter(NLP, leeftijd >= 40 & indexdate <= '2020-01-01' & (start_icpc == 'R81' | start_icpc == 'R78'))
NLP <- subset(NLP, select = -c(leeftijd, start_icpc))
NLP <- filter(NLP, !is.na(dyspnoea) & !is.na(fever) & !is.na(cough) & !is.na(confusion) & !is.na(chest_pain) & !is.na(chills) & !is.na(ill_appearance) & !is.na(crackles) & !is.na(sputum))
# Deduplicate
NLP <- NLP %>%
  arrange(rin, indexdate) %>%
  group_by(rin, indexdate) %>%
  mutate(
    n = row_number()) %>%
  filter(n == 1) %>%
  ungroup() %>%
  subset(select = -n)

## Merge two dataframes
E <- left_join(E, NLP, by = c('rin', 'indexdate', 'geslacht'))
rm(NLP)

## Create datasets with varying handling of these missings
E_complete <- filter(E, !is.na(dyspnoea)) # complete case (excl. episodes with no free text)
E_impute <- E %>% # missing NLP values imputed with 2 ('not reported')
  mutate(
    dyspnoea = ifelse(is.na(dyspnoea), 2, dyspnoea),
    fever = ifelse(is.na(fever), 2, fever),
    cough = ifelse(is.na(cough), 2, cough),
    confusion = ifelse(is.na(confusion), 2, confusion),
    chest_pain = ifelse(is.na(chest_pain), 2, chest_pain),
    chills = ifelse(is.na(chills), 2, chills),
    ill_appearance = ifelse(is.na(ill_appearance), 2, ill_appearance),
    crackles = ifelse(is.na(crackles), 2, crackles),
    sputum = ifelse(is.na(sputum), 2, sputum)
  )
E_replace <- E_impute %>% # Replace all non-reported values with absent
  mutate(
    dyspnoea = ifelse(dyspnoea == 2, 0, dyspnoea),
    fever = ifelse(fever == 2, 0, fever),
    cough = ifelse(cough == 2, 0, cough),
    confusion = ifelse(confusion == 2, 0, confusion),
    chest_pain = ifelse(chest_pain == 2, 0, chest_pain),
    chills = ifelse(chills == 2, 0, chills),
    ill_appearance = ifelse(ill_appearance == 2, 0, ill_appearance),
    crackles = ifelse(crackles == 2, 0, crackles),
    sputum = ifelse(sputum == 2, 0, sputum)
  )

## Save dataframes
write.csv(E_complete, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_complete_case.csv')
write.csv(E_impute, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_imputed.csv')
write.csv(E_replace, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_replaced.csv')


## >> Validation dataset

A$start_epi <- ymd(A$start_epi)
A <- A %>%
  rename(
    geslacht = geslachtx,
    leeftijd = leeftijd_epi,
    indexdate = start_epi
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
    jaar = year(indexdate),
    outcome_hosp = ifelse(!is.na(opnamedatum) == T, 1, 0),
    outcome_mort = ifelse(!is.na(ovldat) == T, 1, 0)
  )

## Keep only relevant variables of anha dataset
A <- subset(A, select = c(rin, indexdate, start_icpc, leeftijd, geslacht, aant_hvz, opname_1j, pneumonie, malign_excl_huid, copd_astma, dementie, influenza_vacc, immunosupp, inhalatiemed, ab_alg_voor_epi, med_antidepr, outcome, smokstatus, diabetes, malign_excl_huid, dementie, copd_astma))


## Clean NLP extra data
NLP_A <- NLP_A %>%
  rename(
    rin = RINPERSOON,
    indexdate = start_epi,
    geslacht = geslachtx,
    dyspnoea = Dyspnoe_NLP,
    fever = Koorts_NLP,
    cough = Hoesten_NLP,
    confusion = Verwardheid_NLP,
    chest_pain = Pijn_Borst_NLP,
    chills = Rillingen_NLP,
    ill_appearance = Zieke_Indruk_NLP,
    crackles = Crepitaties_NLP,
    sputum = Sputum_NLP
  ) %>%
  filter(!is.na(rin)) %>%
  subset(select = c(rin, leeftijd, indexdate, start_icpc, geslacht, dyspnoea, fever, cough, confusion, chest_pain, chills, ill_appearance, crackles, sputum))
NLP_A$indexdate <- dmy(NLP_A$indexdate)
NLP_A <- filter(NLP_A, leeftijd >= 40 & (indexdate >= '2022-01-01' & indexdate < '2023-12-01') & (start_icpc == 'R81' | start_icpc == 'R78'))
NLP_A <- subset(NLP_A, select = -c(leeftijd, start_icpc))
# Deduplicate
NLP_A <- NLP_A %>%
  arrange(rin, indexdate) %>%
  group_by(rin, indexdate) %>%
  mutate(
    n = row_number()) %>%
  filter(n == 1) %>%
  ungroup() %>%
  subset(select = -n)

## Merge two dataframes
A <- left_join(A, NLP_A, by = c('rin', 'indexdate', 'geslacht'))
rm(NLP_A)

# Handle missing values of NLP-derived predictors
A_imp <- A %>%
  mutate(
    dyspnoea = ifelse(is.na(dyspnoea), 2, dyspnoea),
    fever = ifelse(is.na(fever), 2, fever),
    cough = ifelse(is.na(cough), 2, cough),
    confusion = ifelse(is.na(confusion), 2, confusion),
    chest_pain = ifelse(is.na(chest_pain), 2, chest_pain),
    chills = ifelse(is.na(chills), 2, chills),
    ill_appearance = ifelse(is.na(ill_appearance), 2, ill_appearance),
    crackles = ifelse(is.na(crackles), 2, crackles),
    sputum = ifelse(is.na(sputum), 2, sputum)
  )
A_rep <- A_imp %>%
  mutate(
    dyspnoea = ifelse(dyspnoea == 2, 0, dyspnoea),
    fever = ifelse(fever == 2, 0, fever),
    cough = ifelse(cough == 2, 0, cough),
    confusion = ifelse(confusion == 2, 0, confusion),
    chest_pain = ifelse(chest_pain == 2, 0, chest_pain),
    chills = ifelse(chills == 2, 0, chills),
    ill_appearance = ifelse(ill_appearance == 2, 0, ill_appearance),
    crackles = ifelse(crackles == 2, 0, crackles),
    sputum = ifelse(sputum == 2, 0, sputum)
  )

## Save dataframes
write.csv(A_imp, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_imputed_ANHA.csv')
write.csv(A_rep, 'H:/Merijn/Extern cohort (JHN)/NLP add-on study/Dataframes/ELEMENT_NLP_add-on_replaced_ANHA.csv')
