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

run_pred        <- TRUE                     # TRUE or FALSE
n_draws         <- 10000                     # number of parameter draws
followup_times  <- seq(0, 24, by = 1)   # follow-up (survival) times to predict at
cov_time_months <- seq(0, 7 * 12, by = 12)  # values of the time_months COVARIATE
draw_seed       <- 20261006                 # for reproducible draws
save_draws      <- TRUE                     # also save draw-level curves (.rds)
draw_save_times <- seq(0, 24, by = 1)   # follow-up times kept in the draw file


#Load saved survival prepped datasets
mod_breast_elg <- fread("surv_model_elg_data.csv")
mod_lung_elg <- fread("surv_model_elg_data.csv")
mod_colorectal_elg <- fread("surv_model_elg_data.csv")

mod_breast_full <- fread("surv_model_full_data.csv")
mod_lung_full <- fread("surv_model_full_data.csv")
mod_colorectal_full <- fread("surv_model_full_data.csv")


# ------------------------------------------------------------------------------
# 1) Load saved models back into model lists
# ------------------------------------------------------------------------------

#Functions to load presaved models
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
  summary_path <- paste0(base_path, "model_fit_summary_", cancer, "_", sample, ".csv")
  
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

## Apply & load

# Eligible sample models ---
breast_models_elg <- load_surv_models(
  cancer          = "breast",
  analytic_folder = "Analytic_Breast",
  sample          = "elg"
)

lung_models_elg <- load_surv_models(
  cancer          = "lung",
  analytic_folder = "Analytic_Lung",
  sample          = "elg"
)

colorectal_models_elg <- load_surv_models(
  cancer          = "colorectal",
  analytic_folder = "Analytic_Colon",
  sample          = "elg"
)

# Full sample models ---
breast_models_full <- load_surv_models(
  cancer          = "breast",
  analytic_folder = "Analytic_Breast",
  sample          = "full"
)

lung_models_full <- load_surv_models(
  cancer          = "lung",
  analytic_folder = "Analytic_Lung",
  sample          = "full"
)

colorectal_models_full <- load_surv_models(
  cancer          = "colorectal",
  analytic_folder = "Analytic_Colon",
  sample          = "full"
)


# ------------------------------------------------------------------------------
# 2a) Final model selections
# ------------------------------------------------------------------------------

# Eligible sample, Cancer Deaths ---

breast_localized_ca_elg_final_model <- breast_models_elg$models$localized$ca$llogis
breast_regional_ca_elg_final_model <- breast_models_elg$models$regional$ca$llogis
breast_distant_ca_elg_final_model <- breast_models_elg$models$distant$ca$gengamma

lung_localized_ca_elg_final_model <- lung_models_elg$models$localized$ca$lnorm
lung_regional_ca_elg_final_model <- lung_models_elg$models$regional$ca$gengamma
lung_distant_ca_elg_final_model <- lung_models_elg$models$distant$ca$gengamma

colorectal_localized_ca_elg_final_model <- colorectal_models_elg$models$localized$ca$lnorm
colorectal_regional_ca_elg_final_model <- colorectal_models_elg$models$regional$ca$gengamma 
colorectal_distant_ca_elg_final_model <- colorectal_models_elg$models$distant$ca$gengamma

# Eligible sample, All Deaths ---

breast_localized_all_elg_final_model <- breast_models_elg$models$localized$all$llogis
breast_regional_all_elg_final_model <- breast_models_elg$models$regional$all$weibull 
breast_distant_all_elg_final_model <- breast_models_elg$models$distant$all$gengamma

lung_localized_all_elg_final_model <- lung_models_elg$models$localized$all$gengamma
lung_regional_all_elg_final_model <- lung_models_elg$models$regional$all$gengamma
lung_distant_all_elg_final_model <- lung_models_elg$models$distant$all$gengamma

colorectal_localized_all_elg_final_model <- colorectal_models_elg$models$localized$all$lnorm
colorectal_regional_all_elg_final_model <- colorectal_models_elg$models$regional$all$gengamma
colorectal_distant_all_elg_final_model <- colorectal_models_elg$models$distant$all$gengamma


# Full sample, Cancer Deaths ---

breast_localized_ca_full_final_model <- breast_models_full$models$localized$ca$llogis
breast_regional_ca_full_final_model <- breast_models_full$models$regional$ca$llogis
breast_distant_ca_full_final_model <- breast_models_full$models$distant$ca$gengamma

lung_localized_ca_full_final_model <- lung_models_full$models$localized$ca$lnorm
lung_regional_ca_full_final_model <- lung_models_full$models$regional$ca$gengamma
lung_distant_ca_full_final_model <- lung_models_full$models$distant$ca$gengamma

colorectal_localized_ca_full_final_model <- colorectal_models_full$models$localized$ca$gengamma
colorectal_regional_ca_full_final_model <- colorectal_models_full$models$regional$ca$lnorm
colorectal_distant_ca_full_final_model <- colorectal_models_full$models$distant$ca$gengamma

# Full sample, All Deaths ---

breast_localized_all_full_final_model <- breast_models_full$models$localized$all$weibull
breast_regional_all_full_final_model <- breast_models_full$models$regional$all$weibull
breast_distant_all_full_final_model <- breast_models_full$models$distant$all$gengamma

lung_localized_all_full_final_model <- lung_models_full$models$localized$all$gengamma
lung_regional_all_full_final_model <- lung_models_full$models$regional$all$gengamma
lung_distant_all_full_final_model <- lung_models_full$models$distant$all$gengamma

colorectal_localized_all_full_final_model <- colorectal_models_full$models$localized$all$lnorm
colorectal_regional_all_full_final_model <- colorectal_models_full$models$regional$all$lnorm
colorectal_distant_all_full_final_model <- colorectal_models_full$models$distant$all$gengamma

# ------------------------------------------------------------------------------
# 2b) Assemble final models into the models$<stage>$<outcome> structure
# ------------------------------------------------------------------------------

stages   <- c("Localized", "Regional", "Distant")
outcomes <- c("all", "ca")
samples  <- c("elg", "full")
cancers  <- c("breast", "lung", "colorectal")

build_final_model_list <- function(cancer, sample) {
  setNames(
    lapply(stages, function(stage) {
      setNames(
        lapply(outcomes, function(outcome) {
          var_name <- paste0(cancer, "_", tolower(stage), "_", outcome, "_", sample, "_final_model")
          if (!exists(var_name)) stop("Missing final model object: ", var_name)
          get(var_name)
        }),
        outcomes
      )
    }),
    tolower(stages)
  )
}

# final_models$elg$lung$localized$ca  ==  lung_localized_ca_elg_final_model
final_models <- lapply(setNames(samples, samples), function(s) {
  lapply(setNames(cancers, cancers), function(cancer) {
    build_final_model_list(cancer, s)
  })
})


# ==============================================================================
# 3) Generate weighted predicted survival probabilities WITH parameter uncertainty
# ==============================================================================

get_model_covnames <- function(mod) {
  cn <- NULL
  if (!is.null(mod$data) && !is.null(mod$data$m)) {
    cn <- attr(mod$data$m, "covnames")
  }
  if (is.null(cn) && !is.null(mod$covdata)) {
    cn <- mod$covdata$covnames
  }
  cn   # NULL means "could not determine" -> check is skipped
}

surv_from_draws <- function(mod, pars, times) {
  
  pnames <- mod$dlist$pars
  pars   <- as.matrix(pars)[, pnames, drop = FALSE]
  
  B  <- nrow(pars)
  nt <- length(times)
  q       <- rep(times, each = B)
  arglist <- lapply(pnames, function(p) rep(pars[, p], times = nt))
  names(arglist) <- pnames
  
  S <- 1 - do.call(mod$dfns$p, c(list(q), arglist))
  
  matrix(S, nrow = B, ncol = nt)
}

draw_weighted_surv <- function(mod, grid, nstrata, wts, times, B, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  stopifnot(length(wts) == nstrata)
  n_blocks <- nrow(grid) / nstrata
  stopifnot(n_blocks == as.integer(n_blocks))
  n_blocks <- as.integer(n_blocks)
  
  sims <- normboot.flexsurvreg(
    mod,
    B         = B,
    newdata   = as.data.frame(grid),
    transform = FALSE,   
    raw       = FALSE
  )
  
  if (!is.list(sims)) sims <- list(sims)
  stopifnot(length(sims) == nrow(grid))
  
  out <- array(0, dim = c(B, length(times), n_blocks))
  
  for (bi in seq_len(n_blocks)) {
    for (si in seq_len(nstrata)) {
      k <- (bi - 1L) * nstrata + si
      out[, , bi] <- out[, , bi] + wts[si] * surv_from_draws(mod, sims[[k]], times)
    }
  }
  
  out
}


weighted_surv_mle <- function(mod, grid, nstrata, wts, times) {
  
  pt <- as.data.table(
    summary(
      mod,
      newdata = as.data.frame(grid),
      t       = times,
      type    = "survival",
      ci      = FALSE,
      tidy    = TRUE
    )
  )
  
  stopifnot(nrow(pt) == nrow(grid) * length(times))
  stopifnot(isTRUE(all.equal(pt$time, rep(times, times = nrow(grid)))))
  
  est <- matrix(pt$est, nrow = length(times), ncol = nrow(grid)) 
  
  n_blocks <- as.integer(nrow(grid) / nstrata)
  res <- matrix(NA_real_, nrow = length(times), ncol = n_blocks)
  
  for (bi in seq_len(n_blocks)) {
    cols <- ((bi - 1L) * nstrata + 1L):(bi * nstrata)
    res[, bi] <- est[, cols, drop = FALSE] %*% wts
  }
  
  res
}


# ------------------------------------------------------------------------------
# 3e) Main prediction function
# ------------------------------------------------------------------------------
gen_surv_predictions <- function(cancer,
                                 mod_data,
                                 models,
                                 analytic_folder,
                                 sample,
                                 B          = n_draws,
                                 times      = followup_times,
                                 tm_values  = cov_time_months,
                                 seed       = draw_seed,
                                 save_draws = TRUE,
                                 draw_times = draw_save_times) {
  
  base_path  <- paste0(analytic_folder, "/prepped/survival/")
  stages     <- c("Localized", "Regional", "Distant")
  extra_var  <- if (cancer == "breast") "receptor" else "sex_cat"
  use_comorb <- sample == "elg"  
  
  group_vars <- c(
    "age_cat",
    "race_ethnicity",
    extra_var,
    if (use_comorb) "comorb_cat"
  )
  
  # --- Fixed population -------------------------------------------------------
  dat <- copy(as.data.table(mod_data))[, c("stage", group_vars), with = FALSE]
  
  n_before <- nrow(dat)
  dat <- na.omit(dat)
  if (nrow(dat) < n_before) {
    message("  dropped ", n_before - nrow(dat),
            " rows with missing covariates when building population weights")
  }
  
  dat[, (group_vars) := lapply(.SD, as.character), .SDcols = group_vars]
  dat[, stage := as.character(stage)]
  
  if (!all(stages %in% unique(dat$stage))) {
    stop("stage values in mod_data do not cover ", paste(stages, collapse = "/"),
         "; found: ", paste(unique(dat$stage), collapse = ", "))
  }
  
  weights_allyears <- dat[, .(n_persons = .N), by = c("stage", group_vars)]
  weights_allyears[, weight_pct := n_persons / sum(n_persons), by = "stage"]
  
  stopifnot(all(abs(weights_allyears[, sum(weight_pct), by = stage]$V1 - 1) < 1e-10))
  
  n_tm <- length(tm_values)
  nt   <- length(times)
  
  # --- Draws by stage and outcome --------------------------------------------
  summ_list  <- list()
  draws_list <- list()
  
  for (st in stages) {
    
    w_st <- weights_allyears[stage == st]
    setorderv(w_st, group_vars)
    
    strata_dt <- w_st[, group_vars, with = FALSE]
    wts       <- w_st$weight_pct
    nstrata   <- nrow(strata_dt)
    
    grid <- rbindlist(lapply(tm_values, function(m) {
      cbind(data.table(time_months = m), copy(strata_dt))
    }))
    
    message("  ", st, ": ", nstrata, " strata x ", n_tm, " time_months values = ",
            nrow(grid), " prediction rows; ",
            format(sum(w_st$n_persons), big.mark = ","), " people")
    
    stage_summ <- data.table(
      stage       = st,
      time_months = rep(tm_values, each = nt),
      time        = rep(times,     times = n_tm)
    )
    
    for (oc in outcomes) {
      
      mod <- models[[tolower(st)]][[oc]]
      if (is.null(mod)) stop("Missing model for stage ", st, ", outcome ", oc)
      
      cn <- get_model_covnames(mod)
      if (!is.null(cn)) {
        miss <- setdiff(cn, names(grid))
        if (length(miss) > 0) {
          stop("Model covariate(s) not in the prediction grid for ", cancer,
               " / ", sample, " / ", st, " / ", oc, ": ",
               paste(miss, collapse = ", "),
               "\n  Model expects: ", paste(cn, collapse = ", "),
               "\n  Grid supplies: ", paste(names(grid), collapse = ", "))
        }
      }
      
      Sw <- draw_weighted_surv(
        mod     = mod,
        grid    = grid,
        nstrata = nstrata,
        wts     = wts,
        times   = times,
        B       = B,
        seed    = seed
      )
      
      est_mle <- weighted_surv_mle(mod, grid, nstrata, wts, times)
      
      mean_mat <- apply(Sw, c(2, 3), mean)                                  
      q_arr    <- apply(Sw, c(2, 3), quantile, probs = c(0.025, 0.975),
                        na.rm = TRUE)                                       
      
      sfx <- if (oc == "ca") "_ca" else ""
      stage_summ[, (paste0("weighted_est",  sfx)) := as.vector(est_mle)]
      stage_summ[, (paste0("weighted_mean", sfx)) := as.vector(mean_mat)]
      stage_summ[, (paste0("weighted_lcl",  sfx)) := as.vector(q_arr[1, , ])]
      stage_summ[, (paste0("weighted_ucl",  sfx)) := as.vector(q_arr[2, , ])]
      
      if (save_draws) {
        ti <- which(times %in% draw_times)
        draws_list[[paste(st, oc)]] <- data.table(
          stage         = st,
          outcome       = oc,
          time_months   = rep(tm_values, each = B * length(ti)),
          time          = rep(rep(times[ti], each = B), times = n_tm),
          draw          = rep(seq_len(B), times = length(ti) * n_tm),
          weighted_surv = as.vector(Sw[, ti, , drop = FALSE])
        )
      }
    }
    
    summ_list[[st]] <- stage_summ
  }
  
  weighted_preds <- rbindlist(summ_list)
  
  weighted_preds[, stage := factor(stage, levels = stages)]
  setorder(weighted_preds, stage, time_months, time)

  
  setcolorder(
    weighted_preds,
    c("stage", "time_months", "time",
      "weighted_est",    "weighted_mean",    "weighted_lcl",    "weighted_ucl",
      "weighted_est_ca", "weighted_mean_ca", "weighted_lcl_ca", "weighted_ucl_ca")
  )
  
  est_cols <- setdiff(names(weighted_preds), c("stage", "time_months", "time"))
  
  if (weighted_preds[, any(is.na(.SD)), .SDcols = est_cols]) {
    warning("NA values in weighted predictions for ", cancer, " (", sample, ")")
  }
  if (weighted_preds[, any(weighted_lcl > weighted_mean + 1e-8 |
                           weighted_ucl < weighted_mean - 1e-8 |
                           weighted_lcl_ca > weighted_mean_ca + 1e-8 |
                           weighted_ucl_ca < weighted_mean_ca - 1e-8)]) {
    warning("Interval does not contain the mean for ", cancer, " (", sample, ")")
  }
  if (weighted_preds[, any(unlist(.SD) < 0 | unlist(.SD) > 1), .SDcols = est_cols]) {
    warning("Weighted survival outside [0, 1] for ", cancer, " (", sample, ")")
  }
  if (weighted_preds[, any(diff(weighted_mean) > 1e-8),
                     by = .(stage, time_months)][, any(V1)]) {
    warning("Non-monotonic weighted survival curve for ", cancer, " (", sample, ")")
  }
  
  # --- Save -------------------------------------------------------------------
  write.csv(
    weighted_preds,
    file      = paste0(base_path, "weighted_preds_bootstrapped_", cancer, "_", sample, ".csv"),
    na        = "",
    row.names = FALSE
  )
  
  if (save_draws) {
    saveRDS(
      rbindlist(draws_list),
      file = paste0(base_path, "weighted_pred_draws_", cancer, "_", sample, ".rds")
    )
  }
  
  return(weighted_preds)
}


### Apply

analytic_folder_map <- c(
  breast     = "Analytic_Breast",
  lung       = "Analytic_Lung",
  colorectal = "Analytic_Colon"
)

if (run_pred == TRUE) {
  
  preds <- list()
  
  for (cancer in cancers) {
    for (s in samples) {
      
      message("----------------------------------------")
      message("Starting ", cancer, " (", s, ") with ", n_draws, " draws...")
      t0 <- Sys.time()
      
      mod_data_obj <- get(paste0("mod_", cancer, "_", s))
      
      preds[[cancer]][[s]] <- gen_surv_predictions(
        cancer          = cancer,
        mod_data        = mod_data_obj,
        models          = final_models[[s]][[cancer]],
        analytic_folder = analytic_folder_map[[cancer]],
        sample          = s,
        B               = n_draws,
        times           = followup_times,
        tm_values       = cov_time_months,
        seed            = draw_seed,
        save_draws      = save_draws,
        draw_times      = draw_save_times
      )
      
      message(
        "Finished ", cancer, " (", s, ") in ",
        round(difftime(Sys.time(), t0, units = "secs"), 1),
        " seconds."
      )
      
    }
  }
  
  preds_breast_elg      <- preds$breast$elg
  preds_breast_full     <- preds$breast$full
  preds_lung_elg        <- preds$lung$elg
  preds_lung_full       <- preds$lung$full
  preds_colorectal_elg  <- preds$colorectal$elg
  preds_colorectal_full <- preds$colorectal$full
  
}

est_cols <- setdiff(names(preds_breast_elg), c("stage", "time_months", "time"))
preds_breast_elg[, .(min = min(unlist(.SD)), max = max(unlist(.SD))), .SDcols = est_cols]

est_cols <- setdiff(names(preds_breast_full), c("stage", "time_months", "time"))
preds_breast_full[, .(min = min(unlist(.SD)), max = max(unlist(.SD))), .SDcols = est_cols]