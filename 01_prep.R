### Breast, Lung, and Colorectal Survival Trends ### 

# Set up environment ---------------------------------------------------------------------
rm(list = ls())
gc()

library(data.table)
library(tidyverse)
library(lubridate)
library(dplyr)

setwd("")

# Function for prepping survival datasets for each cancer --------------------------------
prep_survival_data <- function(cancer, analytic_folder) {
  
  #Load data
  seer <- fread(paste0(analytic_folder,"/prepped/combined_trmt_full_min_date_1yr.csv"))
  message(paste0("All dx: ", length(unique(seer$patient_id))))
  
  #Restrict years
  seer <- seer[, dx_year := year(dx_date)]
  seer <- seer[!(dx_year%in%c(2019, 2018)) & dx_year >=2010]
  message(paste0("All dx 2010-2017: ", length(unique(seer$patient_id))))
  seer$dx_year <- as.factor(seer$dx_year)
  
  #Remove patients with a prior cancer dx before analytic period/age 65
  seer <- seer[prior_same_cancer==0]
  message(paste0("No prior cancer: ", length(unique(seer$patient_id))))
  
  #Remove patients with a missing diagnosis month
  seer <- seer[is.na(pt_missing_month_dx_flag)]
  message(paste0("No missing dx month: ", length(unique(seer$patient_id))))
  
  #Remove patients with multiple primary diagnoses in same month
  seer[, max_diag := max(diag_id), by = "patient_id"]
  seer <- seer[max_diag == 1]
  message(paste0("Only one primary dx: ", length(unique(seer$patient_id))))
  
  #Stage
  seer <- seer[stage=="", stage := NA]
  seer <- seer[!is.na(stage)] #no missing
  seer <- seer[stage!= "In Situ"] #no in situ
  seer <- seer[, stage:=factor(stage, levels = c("Localized", "Regional", "Distant"))]
  message(paste0("Only local, reg, or dist stage: ", length(unique(seer$patient_id))))

  #Age groups
  seer <- seer[, age_cat := ifelse(agerecodewithsingleages_and_100 < 75, "65-74", #will become 66-74 for main analysis
                                   ifelse(agerecodewithsingleages_and_100 >= 75 & agerecodewithsingleages_and_100 < 85, "75-84",
                                          ifelse(agerecodewithsingleages_and_100 >= 85, "85-100", NA)))]
 
  #Sex
  seer <- seer[, sex_cat:=ifelse(sex==1, "Male", "Female")]
  
  #Race/Ethnicity
  seer <- seer[race_ethnicity!="" & race_ethnicity!="Unknown"]
  message(paste0("No missing race/ethn: ", length(unique(seer$patient_id))))
  
  #Add Comorditiy
  comorb <- fread(paste0(analytic_folder,"/SEER_comorb.csv")) #read in comorb data
  comorb <- comorb[, .(PATIENT_ID, CHARLSON)]
  names(comorb) <- tolower(names(comorb))
  seer <- merge(seer, comorb, all.x = TRUE, by = "patient_id") #merge
  #categorize
  seer[!is.na(charlson), comorb_cat := ifelse(charlson == 0, "None: 0",
                                                 ifelse(charlson %in% 1:2, "Mild: 1-2",
                                                        ifelse(charlson %in% 3:4, "Moderate: 3-4", "Severe: 5+" )))] 
  
  #Censor date 
  seer <- seer[censor_date==ymd("2019-12-31"), censor_date:=ymd("2020-01-01")]
  
  #Add 24 month censor date
  seer[, month_24 := ymd(dx_date) + years(2)]
  seer[, censor_24mo := min(month_24, censor_date, na.rm = TRUE), by = "patient_id"] #any censor reason or only lost to follow up? 
  
  #Follow days per patient
  seer[, follow_months := interval(ymd(dx_date), ymd(censor_date)) %/% months(1)]
  seer[, follow_months_24mo := interval(ymd(dx_date), ymd(censor_24mo))%/%months(1)]
  seer <- seer[, c("follow_months_24mo"):=as.numeric(follow_months_24mo)]
  seer <- seer[(dx_date==death_date) | (dx_date==censor_date), c("follow_months_24mo"):=0.3]

  #Death flag (general)
  seer[, death_flag := ifelse(!is.na(death_date), 1, 0), by = "patient_id"]
  
  #Death flag within 2 yrs of dx (general)
  seer[, death_24mo_flag := ifelse(!is.na(death_date) & death_date <= month_24, 1, 0), by = "patient_id"] 

  #Cancer death flag within 2 yrs of dx
  seer[, ca_death_24mo_flag := ifelse(!is.na(death_date) & death_date <= month_24
                                      & seercausespecificdeathclassific==1, 1, 0), by = "patient_id"]
  
  #Breast cancer only
  if(cancer == "breast") {
    
    #Receptor status
    seer <- seer[hr_status==1 & her2_status==0, receptor:="HR+, HER2-"]
    seer <- seer[hr_status==1 & her2_status==1, receptor:="HR+, HER2+"]
    seer <- seer[hr_status==0 & her2_status==1, receptor:="HR-, HER2+"]
    seer <- seer[hr_status==0 & her2_status==0, receptor:="HR-, HER2-"]
    seer <- seer[is.na(hr_status) | is.na(her2_status), receptor:="Unknown"]
    
    #Only females
    seer <- seer[sex==2]
    seer <- seer[, sex_cat := sex] #needs to be constant number for model consistency
    message(paste0("Breast cancer only, only females: ", length(unique(seer$patient_id))))
    
  } else {
    print("Keeping males and females for lung and colorectal cancer and setting receptor status to 1")
    
    #Receptor status (keeping constant for more consistency in coding)
    seer <- seer[, receptor := 1]
    
  }
  
  #Save
  write.csv(seer, paste0(analytic_folder,"/prepped/survival/survival_input.csv"), na = "", row.names = F)
  
  #Return dataset
  return(seer)
}

#Apply functions ------------------------------------------------------------------------
seer_breast <- prep_survival_data(cancer = "breast", analytic_folder = "Analytic_Breast") 
seer_lung <- prep_survival_data(cancer = "lung", analytic_folder = "Analytic_Lung") 
seer_colorectal <- prep_survival_data(cancer = "colorectal", analytic_folder = "Analytic_Colon") 



