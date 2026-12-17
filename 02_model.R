# ------------------------------------------------------------------------------
# Set up environment
# ------------------------------------------------------------------------------
library(data.table)
suppressPackageStartupMessages(library(tidyverse))
library(survminer)
library(flexsurv)
library(ggsurvfit)
library(viridis)

options(scipen = 999)

setwd("")

### ------------------------------------------------------------ ###
run_data_prep <- TRUE #TRUE or FALSE
run_models <- TRUE #TRUE or FALSE
run_model_tables <- TRUE #TRUE or FALSE
sample     <- "elg"   # "elg" = eligible sample (includes comorb_cat); or "full" = full sample
### ------------------------------------------------------------ ###

# Derived from sample flag - no need to change this
use_comorb <- sample == "elg"

# ------------------------------------------------------------------------------
# 1) Prepping survival analysis datasets for models
# ------------------------------------------------------------------------------
if(run_data_prep == TRUE) {
  
  prep_model_data <- function(cancer, analytic_folder) {
    
    message(paste0("Prepping model dataset for: ", cancer))
    
    #Load data
    seer <- fread(paste0(analytic_folder,"/prepped/survival/survival_input.csv"))
    
    if (use_comorb) {
      # Eligible sample: filter on Medicare eligibility and non-missing comorbidity
      message(paste0("Starting N: ", length(unique(seer$patient_id))))
      mod_data <- seer[agerecodewithsingleages_and_100 >= 66] #adding 66+ to be consistent with comorbidity index methods
      message(paste0("66+: ", length(unique(mod_data$patient_id))))
      mod_data <- mod_data[age_cat == "65-74", age_cat := "66-74"] #adjusting age_cat to match 66+ restriction
      mod_data <- mod_data[part_ab_exclude == 0 & part_c_exclude == 0 & mbsf_exclude_pre == 0] #took out part D restriction and also excluded pts not in MBSF files
      message(paste0("Cont. parts A & B enrollment & exclude part C: ", length(unique(mod_data$patient_id))))
      mod_data <- mod_data[comorb_cat != "" & !is.na(comorb_cat)]
      message(paste0("No missing comorb (final elg sample N): ", length(unique(mod_data$patient_id))))
      mod_data[, comorb_cat := relevel(as.factor(comorb_cat), ref = "None: 0")]
    } else {
      # Full sample: drop comorbidity
      mod_data <- seer[, comorb_cat := NULL]
      message(paste0("Full sample N: ", length(unique(mod_data$patient_id))))
    }
    
    #Survival variables & covariates for models
    mod_data <- mod_data[, surv_outcome:=death_24mo_flag]
    mod_data <- mod_data[, ca_surv_outcome:=ca_death_24mo_flag] #cancer specific death outcome
    mod_data <- mod_data[, surv_follow:=follow_months_24mo]
    mod_data <- mod_data[, dx_year:=as.factor(dx_year)]
    mod_data <- mod_data[, race_ethnicity := ifelse(race_ethnicity == "Non-Hispanic AIAN" | race_ethnicity == "Non-Hispanic API", "Non-Hispanic Other",
                                                    ifelse(race_ethnicity == "Non-Hispanic White", "Non-Hispanic White",
                                                           ifelse(race_ethnicity == "Non-Hispanic Black", "Non-Hispanic Black", race_ethnicity)))]
    mod_data <- mod_data[, race_ethnicity:=relevel(as.factor(race_ethnicity), ref = "Non-Hispanic White")]
    mod_data <- mod_data[, time_months:=interval(ymd("2010-01-01"), dx_date)%/%months(1)] 
    #TIME_MONTHS: in months, but describes "years" as in 2010 (0 months), 2011 (12 months), ... , 2017 (84 months)
    
    
    #Get final set of variables and by unique patient
    keep_vars <- c("patient_id", "sequence_number", "seq_all_diag_analytic", "dx_year", "dx_date",
                   "stage", "receptor", "agerecodewithsingleages_and_100", "age_cat", "sex_cat", "race_ethnicity",
                   "death_24mo_flag", "ca_death_24mo_flag",
                   "surv_outcome", "ca_surv_outcome", "surv_follow", "time_months",
                   "censor_reason", "censor_24mo", "month_24",
                   if (use_comorb) "comorb_cat")
    mod_data <- unique(mod_data[, .SD, .SDcols = keep_vars])
    
    
    #Factor receptor status variable and set reference for breast only
    if (cancer == "breast") {
      mod_data[, receptor := relevel(as.factor(receptor), ref = "HR+, HER2-")]
    }
    
    #Save
    fwrite(mod_data, file = paste0(analytic_folder,
                                   "/prepped/survival/surv_model_", sample, "_data.csv"))
    
    #Return dataset
    return(mod_data)
  }
  
  #Apply function
  mod_breast     <- prep_model_data("breast",     "Analytic_Breast")
  mod_lung       <- prep_model_data("lung",        "Analytic_Lung")
  mod_colorectal <- prep_model_data("colorectal",  "Analytic_Colon")
  
} else {
  
  #Load saved survival prepped datasets
  mod_breast <- fread(paste0("Analytic_Breast/prepped/survival/surv_model_", sample, "_data.csv"))
  mod_lung <- fread(paste0("Analytic_Lung/prepped/survival/surv_model_", sample, "_data.csv"))
  mod_colorectal <- fread(paste0("Analytic_Colon/prepped/survival/surv_model_", sample, "_data.csv"))
  
}

# Explore outcome and censor events (endpoints) ------------

endpoint_data <- function(mod_data, cancer) {
  
  message(paste0("Getting endpoint numbers for: ", cancer))
  
  message(paste0("Cancer deaths: ", length(unique(mod_data[ca_surv_outcome==1]$patient_id)))) #cancer death
  message(paste0("Non-cancer deaths: ", length(unique(mod_data[ca_surv_outcome==0 & surv_outcome==1]$patient_id)))) #non-cancer death
  message(paste0("censor evnts: ", length(unique(mod_data[censor_24mo < month_24 & surv_outcome == 0]$patient_id)))) #censor event before 2 yr end of obs (no deaths)
  print(table(mod_data[censor_24mo < month_24 & surv_outcome == 0]$censor_reason)) #should only be lost to FU and 2nd cancer dx
  message(paste0("End of 2 yr follow up: ", length(unique(mod_data[censor_24mo == month_24 & surv_outcome == 0]$patient_id)))) #reached end of 2 yr obs
  
}

endpoint_data(mod_data = mod_breast, cancer = "breast")
endpoint_data(mod_data = mod_colorectal, cancer = "colorectal")
endpoint_data(mod_data = mod_lung, cancer = "lung")
  
# ------------------------------------------------------------------------------
# 2) Generate / load models (evaluate different distribution types)
# ------------------------------------------------------------------------------

if(run_models == TRUE) {
  
  gen_surv_models <- function(cancer, mod_data, analytic_folder) {
    
    base_path <- paste0(analytic_folder, "/prepped/survival/")
    stages    <- c("Localized", "Regional", "Distant")
    extra_var <- if (cancer == "breast") "receptor" else "sex_cat"
    
    # Candidate distributions
    dists <- c(
      "gengamma",
      "gengamma.orig",   
      "weibull",
      "weibullPH",
      "lnorm",
      "llogis"
    )
    
    # Ensure correct race reference
    mod_data[, race_ethnicity := relevel(as.factor(race_ethnicity), ref = "Non-Hispanic White")]
    
    # Master results table
    model_results <- data.table()
    
    fit_model <- function(outcome_var, stage_data, stage_suffix, dist_name) {
      
      model_id <- paste(
        cancer,
        stage_suffix,
        outcome_var,
        dist_name,
        sep = " | "
      )
      
      message("Running model: ", model_id)
      
      covars <- c("time_months", "age_cat", "race_ethnicity", extra_var, if (use_comorb) "comorb_cat")
      
      formula <- as.formula(paste0("Surv(surv_follow, ", outcome_var, ") ~ ", paste(covars, collapse = " + ")))
      
      warning_messages <- c()
      error_message    <- NA_character_
      mod              <- NULL
      aic_val          <- NA_real_
      
      # Fit model safely
      mod <- tryCatch(
        withCallingHandlers(
          flexsurvreg( formula = formula, data = stage_data, dist = dist_name),
          warning = function(w) {
            warning_messages <<- c(warning_messages, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        ),
        error = function(e) {
          error_message <<- conditionMessage(e)
          return(NULL)
        }
      )
      
      # Extract AIC if successful
      if (!is.null(mod)) {
        aic_val <- tryCatch(
          mod$AIC,
          error = function(e) NA_real_
        )
        
        # Save successful model
        saveRDS(mod, file = paste0(base_path, "model_", dist_name, "_", stage_suffix, "_", sample, ".rds"))
      }
      
      # Record results
      model_results <<- rbind(
        model_results,
        data.table(
          cancer      = cancer,
          stage       = stage_suffix,
          outcome     = outcome_var,
          distribution = dist_name,
          AIC         = aic_val,
          warnings    = ifelse(
            length(warning_messages) > 0,
            paste(warning_messages, collapse = " | "),
            NA_character_
          ),
          error       = error_message
        ),
        fill = TRUE
      )
      
      return(mod)
    }
    
    # Main model generation
    models <- lapply(setNames(stages, tolower(stages)), function(stage_id) {
      
      suffix     <- tolower(stage_id)
      stage_data <- mod_data[stage == stage_id]
      
      stage_models <- list(
        all = list(),
        ca  = list()
      )
      
      if (run_models) {
        
        for (dist_name in dists) {
          
          # Overall survival
          stage_models$all[[dist_name]] <- fit_model(
            outcome_var = "surv_outcome",
            stage_data  = stage_data,
            stage_suffix = suffix,
            dist_name   = dist_name
          )
          
          # Cancer-specific survival
          stage_models$ca[[dist_name]] <- fit_model(
            outcome_var = "ca_surv_outcome",
            stage_data  = stage_data,
            stage_suffix = paste0(suffix, "_ca"),
            dist_name   = dist_name
          )
        }
        
      } else {
        
        for (dist_name in dists) {
          
          all_path <- paste0(base_path, "model_", dist_name, "_", suffix, "_", sample, ".rds")
          ca_path <- paste0(base_path, "model_", dist_name, "_", suffix, "_ca_", sample, ".rds")
          
          stage_models$all[[dist_name]] <- if (file.exists(all_path)) {
            readRDS(all_path)
          } else {
            NULL
          }
          
          stage_models$ca[[dist_name]] <- if (file.exists(ca_path)) {
            readRDS(ca_path)
          } else {
            NULL
          }
        }
      }
      
      return(stage_models)
    })
    
    # Save AIC + warnings/errors table
    fwrite(model_results, file = paste0(base_path, "model_fit_summary_", cancer, "_", sample, ".csv"))
    
    # Optional warning summary text file
    warning_rows <- model_results[!is.na(warnings)]
    error_rows   <- model_results[!is.na(error)]
    
    if (nrow(warning_rows) > 0 || nrow(error_rows) > 0) {
      
      log_lines <- c(paste0("=== ", cancer, " | sample: ", sample, " | ", Sys.time(), " ==="))
      
      if (nrow(warning_rows) > 0) {
        log_lines <- c(log_lines, "", "--- WARNINGS ---",
                       apply( warning_rows, 1,
                              function(x) {
                                paste(
                                  x["stage"],
                                  x["outcome"],
                                  x["distribution"],
                                  x["warnings"],
                                  sep = " | "
                                )
                              }
                       )
        )
      }
      
      if (nrow(error_rows) > 0) {
        log_lines <- c(log_lines, "", "--- ERRORS ---",
                       apply(error_rows, 1,
                             function(x) {
                               paste(
                                 x["stage"],
                                 x["outcome"],
                                 x["distribution"],
                                 x["error"],
                                 sep = " | "
                               )
                             }
                       )
        )
      }
      
      writeLines(log_lines, con = paste0(base_path, "model_warnings_errors_", cancer, "_", sample,".txt"
      )
      )
    }
    
    return(list(
      models = models,
      summary = model_results
    ))
  }
  
  
  # ------------------------------------------------------------------------------
  # APPLY
  # ------------------------------------------------------------------------------
  
  breast_models <- gen_surv_models(
    cancer          = "breast",
    mod_data        = mod_breast,
    analytic_folder = "Analytic_Breast"
  )
  
  lung_models <- gen_surv_models(
    cancer          = "lung",
    mod_data        = mod_lung,
    analytic_folder = "Analytic_Lung"
  )
  
  colorectal_models <- gen_surv_models(
    cancer          = "colorectal",
    mod_data        = mod_colorectal,
    analytic_folder = "Analytic_Colon"
  )
  
} else {
  
  # ------------------------------------------------------------------------------
  # Load saved model objects back into nested model lists
  # ------------------------------------------------------------------------------
  
  load_surv_models <- function(cancer, analytic_folder, sample) {
    
    base_path <- paste0(analytic_folder, "/prepped/survival/")
    
    stages <- c("Localized", "Regional", "Distant")
    
    dists <- c(
      "gengamma",
      "gengamma.orig",
      "weibull",
      "weibullPH",
      "lnorm",
      "llogis"
    )
    
    models <- lapply(setNames(stages, tolower(stages)), function(stage_id) {
      
      suffix <- tolower(stage_id)
      
      stage_models <- list(
        all = list(),
        ca  = list()
      )
      
      for (dist_name in dists) {
        
        # Overall survival model
        all_path <- paste0(base_path, "model_", dist_name, "_", suffix, "_", sample, ".rds")
        
        # Cancer-specific survival model
        ca_path <- paste0(base_path, "model_", dist_name, "_", suffix, "_ca_", sample, ".rds")
        
        stage_models$all[[dist_name]] <- if (file.exists(all_path)) {
          readRDS(all_path)
        } else {
          NULL
        }
        
        stage_models$ca[[dist_name]] <- if (file.exists(ca_path)) {
          readRDS(ca_path)
        } else {
          NULL
        }
      }
      
      return(stage_models)
    })
    
    # Load model summary table
    summary_path <- paste0(base_path,"model_fit_summary_",cancer,"_",sample,".csv" )
    
    model_summary <- if (file.exists(summary_path)) {
      fread(summary_path)
    } else {
      NULL
    }
    
    return(list(
      models  = models,
      summary = model_summary
    ))
  }
  
  
  breast_models <- load_surv_models(
    cancer          = "breast",
    analytic_folder = "Analytic_Breast",
    sample          = sample
  )
  
  lung_models <- load_surv_models(
    cancer          = "lung",
    analytic_folder = "Analytic_Lung",
    sample          = sample
  )
  
  colorectal_models <- load_surv_models(
    cancer          = "colorectal",
    analytic_folder = "Analytic_Colon",
    sample          = sample
  )
  
}

# ------------------------------------------------------------------------------
# 3) Identify lowest AIC values
# ------------------------------------------------------------------------------

# Loads model_fit_summary_{cancer}_{sample}.csv (written by gen_surv_models()),
# finds the lowest AIC among distributions within each cancer/stage/outcome group,
# and adds three columns:
#   - min_AIC:        the group's lowest AIC value (repeated across all rows in the group)
#   - lowest_AIC:     TRUE/FALSE, TRUE for every distribution tied at that minimum
#   - lowest_AIC_dist: name of the best-fitting distribution (first match if there's a tie)
# then resaves the file with these columns added.

flag_lowest_aic <- function(cancer_folders = list(breast     = "Analytic_Breast",
                                                  lung       = "Analytic_Lung",
                                                  colorectal = "Analytic_Colon"),
                            sample    = "elg",
                            base_root = "",
                            overwrite = TRUE) {
  
  results <- list()
  
  for (cancer in names(cancer_folders)) {
    
    analytic_folder <- cancer_folders[[cancer]]
    base_path <- paste0(base_root, analytic_folder, "/prepped/survival/")
    fpath     <- paste0(base_path, "model_fit_summary_", cancer, "_", sample, ".csv")
    
    if (!file.exists(fpath)) {
      warning(paste("Missing AIC summary file:", fpath))
      next
    }
    
    dt <- fread(fpath)
    
    # Lowest AIC within each cancer/stage/outcome group (across distributions)
    dt[, min_AIC := suppressWarnings(min(AIC, na.rm = TRUE)), by = .(cancer, stage, outcome)]
    
    # If every AIC in a group is NA/missing, min() returns Inf -- clean that up
    dt[is.infinite(min_AIC), min_AIC := NA_real_]
    
    # TRUE/FALSE flag -- TRUE for every distribution tied at the group's minimum AIC
    dt[, lowest_AIC := !is.na(AIC) & !is.na(min_AIC) & AIC == min_AIC]
    
    # Name of the best-fitting distribution in each group, repeated across all its rows
    # (if there's a tie, this takes the first match -- check "lowest_AIC" to spot ties)
    dt[, lowest_AIC_dist := {
      valid <- !is.na(AIC) & !is.na(min_AIC) & AIC == min_AIC
      if (any(valid)) distribution[which(valid)[1]] else NA_character_
    }, by = .(cancer, stage, outcome)]
    
    results[[cancer]] <- dt
    
    if (overwrite) {
      fwrite(dt, fpath)
    }
  }
  
  return(results)
}

# Call the function -----------------------------------------------------------------------
aic_flagged <- flag_lowest_aic(
  cancer_folders = list(breast = "Analytic_Breast", lung = "Analytic_Lung", colorectal = "Analytic_Colon"),
  sample    = sample,
  base_root = "",
  overwrite = TRUE #TRUE or FALSE
)


# ------------------------------------------------------------------------------
# 4) Review and compare model table summaries by distribution type
# ------------------------------------------------------------------------------

if(run_model_tables == TRUE) {
  
  # Helper: extract a tidy "est (L95, U95)" table from one flexsurvreg model object
  extract_flexsurv_summary <- function(mod,
                                       exclude_params = c("shape", "scale", "sigma", "Q",
                                                          "mu", "sdlog", "gamma")) {
    
    if (is.null(mod)) return(NULL)
    
    res <- as.data.table(mod$res, keep.rownames = "variable")
    setnames(res, c("L95%", "U95%"), c("L95", "U95"), skip_absent = TRUE)
    
    # Drop distribution/shape parameters that aren't covariates of interest
    res <- res[!(variable %in% exclude_params)]
    
    if (nrow(res) == 0) return(NULL)
    
    res[, `:=`(est = round(est, 4), L95 = round(L95, 4), U95 = round(U95, 4))]
    res[, value := sprintf("%.4f (%.4f, %.4f)", est, L95, U95)]
    
    return(res[, .(variable, value)])
  }
  
  # Main function: combine distributions side-by-side as columns (rows = coefficients),
  # producing one table per cancer / outcome type (all vs ca) / stage
  combine_survival_model_tables <- function(models_list,           # e.g. list(breast = breast_models, lung = lung_models, colorectal = colorectal_models)
                                            base_root = "",
                                            cancers  = c("breast", "lung", "colorectal"),
                                            stages   = c("localized", "regional", "distant"),
                                            outcomes = c("all", "ca"),
                                            dists    = c("weibull", "weibullPH", "lnorm", "llogis",
                                                         "gengamma", "gengamma.orig"),
                                            exclude_params = c("shape", "scale", "sigma", "Q",
                                                               "mu", "sdlog", "gamma"),
                                            write_out = TRUE) {
    
    results <- list()
    
    for (cancer in cancers) {
      
      cancer_models <- models_list[[cancer]]$models
      
      if (is.null(cancer_models)) {
        warning(paste("No models found for cancer:", cancer))
        next
      }
      
      for (stage in stages) {
        for (outcome in outcomes) {
          
          dfs <- list()
          
          for (dist in dists) {
            
            mod <- cancer_models[[stage]][[outcome]][[dist]]
            dt  <- extract_flexsurv_summary(mod, exclude_params = exclude_params)
            
            if (is.null(dt)) {
              warning(paste("Missing/failed model:", cancer, stage, outcome, dist))
              next
            }
            
            setnames(dt, "value", dist)
            dfs[[dist]] <- dt
          }
          
          if (length(dfs) == 0) next
          
          # Preserve variable order from the first available distribution
          orig_order <- dfs[[1]]$variable
          
          merged <- Reduce(function(x, y) merge(x, y, by = "variable", all = TRUE), dfs)
          merged <- merged[match(orig_order, variable)]
          
          key_name <- paste(cancer, stage, outcome, sep = "_")
          results[[key_name]] <- merged
          
          if (write_out) {
            out_dir <- file.path(base_root, cancer)
            if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
            
            out_file <- file.path(out_dir, paste0("combined_", key_name, "_", sample, ".csv"))
            fwrite(merged, out_file)
          }
        }
      }
    }
    
    return(results)
  }
  
  # Call the function -----------------------------------------------------------------------
  combined_survival_results <- combine_survival_model_tables(
    models_list = list(
      breast     = breast_models,
      lung       = lung_models,
      colorectal = colorectal_models
    ),
    base_root = "",
    cancers   = c("breast", "lung", "colorectal"),
    stages    = c("localized", "regional", "distant"),
    outcomes  = c("all", "ca"),
    dists     = c("weibull", "weibullPH", "lnorm", "llogis", "gengamma", "gengamma.orig"),
    write_out = TRUE
  )
  
} else {
  message("Model table comparisons already created and saved.")
}


