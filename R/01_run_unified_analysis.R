# ==============================================================================
# R/01_run_unified_analysis.R
# Unified Bayesian Common-Currency Pipeline in Stan (CmdStanR)
#
# Extensions integrated:
#   1. Balanced density-dependent Take & Give (take_density_dependent = 1)
#   2. Multi-stage Take with stage-specific mortality D_i
#   3. Carrying capacity ceiling (K) & 30-year quasi-extinction indicators (N_crit)
# ==============================================================================

suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(dplyr)
  library(tidyr)
  library(loo)
})

options(cmdstanr_warn_inits = FALSE)

# ------------------------------- RUN CONTROL ----------------------------------
RUN_PHASE <- tolower(Sys.getenv("RUN_PHASE", unset = "all"))
VALID_PHASES <- c("math_verify", "marss_verify", "baseline", "sensitivity", "stress_test", "all")
if (!RUN_PHASE %in% VALID_PHASES) {
  stop("RUN_PHASE must be one of: ", paste(VALID_PHASES, collapse = ", "))
}

SPECIES_PRESET <- tolower(Sys.getenv("SPECIES_PRESET", unset = "generic"))
if (!SPECIES_PRESET %in% c("generic", "leatherback")) {
  stop("SPECIES_PRESET must be 'generic' or 'leatherback'.")
}

OUT_DIR <- Sys.getenv("OUT_DIR", unset = "outputs_unified_stan")
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- as.integer(Sys.getenv("SEED", unset = "20261026"))
CHAINS <- as.integer(Sys.getenv("CHAINS", unset = "4"))
ITER_WARMUP <- as.integer(Sys.getenv("ITER_WARMUP", unset = "1000"))
ITER_SAMPLING <- as.integer(Sys.getenv("ITER_SAMPLING", unset = "2000"))
N_REPS <- as.integer(Sys.getenv("N_REPS", unset = "3"))
N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", unset = "5"))
ADAPT_DELTA <- as.numeric(Sys.getenv("ADAPT_DELTA", unset = "0.95"))
MAX_TREEDEPTH <- as.integer(Sys.getenv("MAX_TREEDEPTH", unset = "10"))
REFRESH <- as.integer(Sys.getenv("REFRESH", unset = "250"))

log_msg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
  flush.console()
}

# ------------------------ LIFE-HISTORY PARAMETER TABLE ------------------------
get_life_history_params <- function(preset = "generic") {
  if (preset == "generic") {
    # Option B: Generic / Archetypal Sea Turtle Parameterization
    # All vital-rate distributions active (sd > 0) for full uncertainty propagation
    list(
      cf         = list(mean = 4.0,          sd = 0.8),    # Clutches per female per nesting year
      cs         = list(mean = 100.0,        sd = 15.0),   # Eggs per clutch
      ri         = list(mean = 3.0,          sd = 0.5),    # Remigration interval (years)
      linf       = list(mean = 100.0,        sd = 5.0),    # VBGF asymptotic length (cm SCL)
      k          = list(mean = 0.15,         sd = 0.02),   # VBGF Brody growth coefficient (yr^-1)
      t0         = list(mean = -0.50,        sd = 0.10),   # VBGF theoretical age at zero length (yr)
      theta_mat  = list(mean = 0.90,         sd = 0.02),   # Maturity inflection fraction of Linf (90.0 cm)
      sig_mat    = list(mean = 4.50,         sd = 0.75),   # Logistic maturity transition scale (cm SCL)
      mat_p      = 0.99,                                   # Forced maturity cutoff (99.0 cm SCL)
      phi_day1   = list(mean = sqrt(0.10),   sd = 0.045),  # Terrestrial + hatchling dispersal survival
      phi_day1_1 = list(mean = sqrt(0.10),   sd = 0.045),  # Remainder of first-year pelagic survival (Phi_yr1 = 0.10 +/- 0.02)
      phi_juv    = list(mean = 0.82,         sd = 0.04),   # Annual juvenile survival
      phi_adult  = list(mean = 0.90,         sd = 0.02),   # Annual adult survival
      pf         = list(mean = 0.65,         sd = 0.05),   # Primary female hatchling proportion
      em_0       = list(mean = 0.60,         sd = 0.05),   # Counterfactual nest emergence success
      em_1       = list(mean = 0.75,         sd = 0.05)    # Protected nest emergence success (+0.15 lift)
    )
  } else {
    # Option A: West Pacific Leatherback (ESA Status Review 2020)
    list(
      cf         = list(mean = 5.5,          sd = 1.6),
      cs         = list(mean = 77.9,         sd = 2.35),
      ri         = list(mean = 3.06,         sd = 0.50),
      linf       = list(mean = 142.7,        sd = 4.0),
      k          = list(mean = 0.2262,       sd = 0.021),
      t0         = list(mean = -0.17,        sd = 0.05),
      theta_mat  = list(mean = 0.975,        sd = 0.015),
      sig_mat    = list(mean = 6.3399,       sd = 1.00),
      mat_p      = 0.99,
      phi_day1   = list(mean = 0.25,         sd = 0.04),
      phi_day1_1 = list(mean = 0.25,         sd = 0.04),
      phi_juv    = list(mean = 0.81,         sd = 0.03),
      phi_adult  = list(mean = 0.893,        sd = 0.013),
      pf         = list(mean = 0.73,         sd = 0.05),
      em_0       = list(mean = 0.60,         sd = 0.05),
      em_1       = list(mean = 0.70,         sd = 0.05)
    )
  }
}

life_history_params <- get_life_history_params(SPECIES_PRESET)

SYNTH_N_YEARS <- 30L
SYNTH_START_YEAR <- 1996L
SYNTH_R_TRUE <- -0.060
SYNTH_N0 <- 500
SYNTH_COHORT_AMP <- 0.22
SYNTH_PROC_SD <- 0.025
SYNTH_OBS_SD <- 0.20

round_up_quota <- function(x, rel_tol = 1e-10) {
  nearest <- round(x)
  near_int <- abs(x - nearest) <= rel_tol * pmax(1, abs(x))
  ceiling(ifelse(near_int, nearest, x))
}

beta_mom <- function(mean_val, sd_val) {
  if (is.na(sd_val) || sd_val <= 0) {
    return(list(active = 0L, alpha = 1.0, beta = 1.0))
  }
  v <- sd_val^2
  max_v <- mean_val * (1.0 - mean_val)
  if (v >= max_v) {
    stop(sprintf("Invalid Beta SD (%.4f) for mean %.4f: variance must be < mean*(1-mean) (%.4f).",
                 sd_val, mean_val, max_v))
  }
  common <- (mean_val * (1.0 - mean_val) / v) - 1.0
  list(active = 1L, alpha = mean_val * common, beta = (1.0 - mean_val) * common)
}

# ---------------------------- STAN COMPILATION --------------------------------
log_msg("Compiling Stan models (preset = '%s')...", SPECIES_PRESET)
mod_unified <- cmdstanr::cmdstan_model("stan/ane_common_currency.stan")
mod_marss   <- cmdstanr::cmdstan_model("stan/marss_beach_heterogeneity.stan")

# ----------------------- SYNTHETIC MONITORING GENERATOR -----------------------
generate_synthetic_monitoring <- function(
    n_years = SYNTH_N_YEARS,
    r_vec = SYNTH_R_TRUE,
    n0_vec = SYNTH_N0,
    p = life_history_params,
    seed = SEED
) {
  set.seed(seed)
  n_sites <- length(r_vec)
  stopifnot(length(n0_vec) == n_sites)
  
  season_shape <- exp(1.8 * cos(2 * pi * (1:12 - 4) / 12))
  monthly_prop <- season_shape / sum(season_shape)
  
  y_arr <- array(-999.0, dim = c(n_years, 12L, n_sites))
  truth_list <- vector("list", n_sites)
  
  for (k_idx in seq_len(n_sites)) {
    yr_idx <- 0:(n_years - 1L)
    log_nesters <- log(n0_vec[k_idx]) + r_vec[k_idx] * yr_idx +
      SYNTH_COHORT_AMP * sin(2 * pi * yr_idx / p$ri$mean + 0.35 * k_idx) +
      cumsum(rnorm(n_years, 0, SYNTH_PROC_SD))
    true_nesters <- exp(log_nesters)
    true_nests <- true_nesters * p$cf$mean
    
    for (t in seq_len(n_years)) {
      mu_m <- true_nests[t] * monthly_prop
      obs_m <- rlnorm(12L, meanlog = log(pmax(mu_m, 1e-6)), sdlog = SYNTH_OBS_SD)
      y_arr[t, , k_idx] <- log(obs_m)
    }
    
    truth_list[[k_idx]] <- data.frame(
      Site = k_idx,
      Year_Idx = seq_len(n_years),
      Year = SYNTH_START_YEAR + seq_len(n_years) - 1L,
      True_Nesters = true_nesters,
      True_Annual_Nests = true_nests
    )
  }
  
  list(y = y_arr, truth = bind_rows(truth_list))
}

# ------------------------- STAN DATA LIST BUILDER -----------------------------
build_stan_data <- function(
    y_arr,
    p = life_history_params,
    use_param_uncertainty = 1L,
    fix_period = 1L,
    benchmark_n0 = 500.0,
    adult_take_per_year = 20.0,
    stage_take_per_year = NULL,                    # Change 2: defaults to adult-only if NULL
    stage_mort_prob = c(1.0, 1.0, 1.0, 1.0, 1.0),  # Change 2: stage mortality probability D_i
    take_density_dependent = 1L,                   # Change 1: 1 = balanced proportional (primary), 0 = constant
    carrying_capacity = 0.0,                       # Change 3: K ceiling (0 = uncapped)
    quasi_ext_threshold = 20.0                     # Change 3: N_crit for quasi-extinction risk
) {
  dims <- dim(y_arr)
  n_years <- dims[1]
  n_months <- dims[2]
  n_sites <- dims[3]
  n_obs_total <- sum(y_arr > -900.0)
  
  scl_min <- round(0.20 * p$linf$mean, 1)
  scl_grid <- seq(scl_min, p$mat_p * p$linf$mean, length.out = 120L)
  ref_fracs <- c(0.25, 0.50, 0.75, p$theta_mat$mean, p$mat_p)
  
  if (is.null(stage_take_per_year)) {
    stage_take_per_year <- c(0.0, 0.0, 0.0, 0.0, adult_take_per_year)
  }
  stopifnot(length(stage_take_per_year) == length(ref_fracs))
  stopifnot(length(stage_mort_prob) == length(ref_fracs))
  
  b_theta <- beta_mom(p$theta_mat$mean, p$theta_mat$sd)
  b_d1    <- beta_mom(p$phi_day1$mean, p$phi_day1$sd)
  b_d1_1  <- beta_mom(p$phi_day1_1$mean, p$phi_day1_1$sd)
  b_juv   <- beta_mom(p$phi_juv$mean, p$phi_juv$sd)
  b_ad    <- beta_mom(p$phi_adult$mean, p$phi_adult$sd)
  b_pf    <- beta_mom(p$pf$mean, p$pf$sd)
  b_em0   <- beta_mom(p$em_0$mean, p$em_0$sd)
  
  lift_mean <- max(0.0, (p$em_1$mean - p$em_0$mean) / (1.0 - p$em_0$mean))
  lift_sd   <- if (p$em_1$sd > 0) p$em_1$sd / (1.0 - p$em_0$mean) else 0.0
  b_lift    <- beta_mom(lift_mean, lift_sd)
  
  list(
    n_years = n_years,
    n_months = n_months,
    n_sites = n_sites,
    y = y_arr,
    n_obs_total = as.integer(n_obs_total),
    fix_period = as.integer(fix_period),
    eta0_mean = log(500.0),
    eta0_sd = 2.5,
    period_mean = 12.0,
    period_sd = 0.5,
    beta_sd = 1.0,
    sigma_X_scale = 0.25,
    sigma_y_scale = 0.50,
    sigma_proc_scale = 0.25,
    site_a_sd = 2.0,
    use_param_uncertainty = as.integer(use_param_uncertainty),
    cf_mean = p$cf$mean,               cf_sd = p$cf$sd,
    cs_mean = p$cs$mean,               cs_sd = p$cs$sd,
    ri_mean = p$ri$mean,               ri_sd = p$ri$sd,
    linf_mean = p$linf$mean,           linf_sd = p$linf$sd,
    k_mean = p$k$mean,                 k_sd = p$k$sd,
    t0_mean = p$t0$mean,               t0_sd = p$t0$sd,
    theta_mat_mean = p$theta_mat$mean,
    theta_mat_active = b_theta$active,
    theta_mat_alpha = b_theta$alpha,
    theta_mat_beta = b_theta$beta,
    sig_mat_mean = p$sig_mat$mean,     sig_mat_sd = p$sig_mat$sd,
    mat_p = p$mat_p,
    phi_day1_mean = p$phi_day1$mean,
    phi_day1_active = b_d1$active,
    phi_day1_alpha = b_d1$alpha,
    phi_day1_beta = b_d1$beta,
    phi_day1_1_mean = p$phi_day1_1$mean,
    phi_day1_1_active = b_d1_1$active,
    phi_day1_1_alpha = b_d1_1$alpha,
    phi_day1_1_beta = b_d1_1$beta,
    phi_juv_mean = p$phi_juv$mean,
    phi_juv_active = b_juv$active,
    phi_juv_alpha = b_juv$alpha,
    phi_juv_beta = b_juv$beta,
    phi_adult_mean = p$phi_adult$mean,
    phi_adult_active = b_ad$active,
    phi_adult_alpha = b_ad$alpha,
    phi_adult_beta = b_ad$beta,
    pf_mean = p$pf$mean,
    pf_active = b_pf$active,
    pf_alpha = b_pf$alpha,
    pf_beta = b_pf$beta,
    em_0_mean = p$em_0$mean,
    em_0_active = b_em0$active,
    em_0_alpha = b_em0$alpha,
    em_0_beta = b_em0$beta,
    lift_mean = lift_mean,
    lift_active = b_lift$active,
    lift_alpha = b_lift$alpha,
    lift_beta = b_lift$beta,
    pathway_horizon = 50L,
    proj_horizon = 30L,
    n_scl_grid = length(scl_grid),
    scl_grid = scl_grid,
    n_ref_sizes = length(ref_fracs),
    ref_size_fracs = ref_fracs,
    adult_take_per_year = adult_take_per_year,
    stage_take_per_year = as.numeric(stage_take_per_year),
    stage_mort_prob = as.numeric(stage_mort_prob),
    benchmark_n0 = benchmark_n0,
    take_density_dependent = as.integer(take_density_dependent),
    carrying_capacity = as.numeric(carrying_capacity),
    quasi_ext_threshold = as.numeric(quasi_ext_threshold)
  )
}

make_unified_init <- function(sdata, jitter = 0.0) {
  n_years <- sdata$n_years
  n_sites <- sdata$n_sites
  init_list <- list(
    eta0 = sdata$eta0_mean + rnorm(1, 0, jitter),
    r = rnorm(1, 0, jitter * 0.2),
    sigma_proc = 0.05 * exp(rnorm(1, 0, jitter)),
    z_proc = rnorm(n_years - 1L, 0, jitter),
    beta_cos = rnorm(n_sites, 0, jitter),
    beta_sin = rnorm(n_sites, 0, jitter),
    period_free = rep(sdata$period_mean, n_sites),
    sigma_tot = rep(0.25 * exp(rnorm(1, 0, jitter)), n_sites),
    rho_proc = rep(0.50, n_sites),
    raw_cf = max(1.1, sdata$cf_mean + rnorm(1, 0, jitter)),
    z_cs = rnorm(1, 0, jitter), z_ri = rnorm(1, 0, jitter),
    z_linf = rnorm(1, 0, jitter), z_k = rnorm(1, 0, jitter),
    z_t0 = rnorm(1, 0, jitter), z_sig_mat = rnorm(1, 0, jitter),
    raw_theta_mat = sdata$theta_mat_mean,
    raw_phi_day1 = sdata$phi_day1_mean,
    raw_phi_day1_1 = sdata$phi_day1_1_mean,
    raw_phi_juv = sdata$phi_juv_mean,
    raw_phi_adult = sdata$phi_adult_mean,
    raw_pf = sdata$pf_mean,
    raw_em_0 = sdata$em_0_mean,
    raw_lift = sdata$lift_mean
  )
  if (n_sites > 1L) init_list$a_free <- rnorm(n_sites - 1L, 0, jitter)
  init_list
}

make_marss_init <- function(mdata, jitter = 0.05) {
  n_years <- mdata$n_years
  n_sites <- mdata$n_sites
  list(
    r_site = rnorm(n_sites, 0, jitter * 0.2),
    eta0_site = rep(mdata$eta0_mean, n_sites) + rnorm(n_sites, 0, jitter),
    sigma_proc = rep(0.05, n_sites),
    z_proc = matrix(rnorm((n_years - 1L) * n_sites, 0, jitter), nrow = n_years - 1L, ncol = n_sites),
    beta_cos = rnorm(n_sites, 0, jitter),
    beta_sin = rnorm(n_sites, 0, jitter),
    period_free = rep(mdata$period_mean, n_sites),
    sigma_tot = rep(0.25, n_sites),
    rho_proc = rep(0.50, n_sites),
    raw_cf = mdata$cf_mean
  )
}

# ---------------- MARSS MULTI-BEACH HETEROGENEITY DIAGNOSTIC ------------------
run_marss_heterogeneity_check <- function(
    y_arr,
    fit_pooled,
    p = life_history_params,
    fix_period = 1L,
    trend_diff_tol = 0.02,
    prob_threshold = 0.90,
    seed = SEED + 500L
) {
  n_sites <- dim(y_arr)[3]
  if (n_sites < 2L) {
    return(data.frame(
      n_sites = n_sites,
      status = "BYPASSED_SINGLE_SITE",
      delta_elpd_loo = NA_real_,
      se_delta_elpd = NA_real_,
      prob_max_trend_diff_gt_tol = NA_real_,
      max_trend_diff_median = NA_real_,
      trend_heterogeneity_flag = FALSE,
      process_asynchrony_flag = FALSE,
      recommendation = "Single monitoring site (K = 1); pooled model applies directly.",
      stringsAsFactors = FALSE
    ))
  }
  
  marss_data <- list(
    n_years = dim(y_arr)[1],
    n_months = dim(y_arr)[2],
    n_sites = n_sites,
    y = y_arr,
    n_obs_total = as.integer(sum(y_arr > -900.0)),
    fix_period = as.integer(fix_period),
    eta0_mean = log(500.0),
    eta0_sd = 2.5,
    period_mean = 12.0,
    period_sd = 0.5,
    beta_sd = 1.0,
    sigma_X_scale = 0.25,
    sigma_y_scale = 0.50,
    sigma_proc_scale = 0.25,
    cf_mean = p$cf$mean,
    cf_sd = p$cf$sd
  )
  
  fit_sep <- mod_marss$sample(
    data = marss_data,
    seed = seed,
    output_dir = tempdir(),
    save_warmup = FALSE,
    init = function() make_marss_init(marss_data, jitter = 0.05),
    chains = CHAINS,
    parallel_chains = CHAINS,
    iter_warmup = ITER_WARMUP,
    iter_sampling = ITER_SAMPLING,
    adapt_delta = ADAPT_DELTA,
    max_treedepth = MAX_TREEDEPTH,
    refresh = REFRESH,
    show_messages = TRUE
  )
  on.exit(unlink(fit_sep$output_files()), add = TRUE)
  
  loo_pooled <- loo::loo(fit_pooled$draws("log_lik"))
  loo_sep    <- loo::loo(fit_sep$draws("log_lik"))
  comp       <- loo::loo_compare(list(pooled = loo_pooled, separate = loo_sep))
  
  delta_elpd <- loo_sep$estimates["elpd_loo", "Estimate"] - loo_pooled$estimates["elpd_loo", "Estimate"]
  se_diff    <- comp[2, "se_diff"]
  
  max_diff_draws <- as.numeric(fit_sep$draws("max_abs_trend_diff", format = "draws_matrix"))
  prob_div       <- mean(max_diff_draws > trend_diff_tol)
  
  trend_flag <- isTRUE(prob_div > prob_threshold)
  async_flag <- isTRUE(!trend_flag && (delta_elpd > 2.0 * se_diff))
  
  rec <- if (trend_flag) {
    "TREND_HETEROGENEITY_FLAGGED: Beaches exhibit divergent long-term trends (r_k); model beaches separately rather than pooling."
  } else if (async_flag) {
    "PROCESS_ASYNCHRONY_NOTE: Beaches share a compatible long-term trend (r) but exhibit out-of-phase annual fluctuations."
  } else {
    "OK: Beach trajectories are compatible with a shared regional metapopulation model."
  }
  
  if (trend_flag) warning(rec, call. = FALSE)
  
  data.frame(
    n_sites = n_sites,
    status = "EVALUATED",
    delta_elpd_loo = delta_elpd,
    se_delta_elpd = se_diff,
    prob_max_trend_diff_gt_tol = prob_div,
    max_trend_diff_median = median(max_diff_draws),
    trend_heterogeneity_flag = trend_flag,
    process_asynchrony_flag = async_flag,
    recommendation = rec,
    stringsAsFactors = FALSE
  )
}

# ----------------------- PHASE 1: MATH VERIFICATION ---------------------------
if (RUN_PHASE %in% c("math_verify", "all")) {
  log_msg("--- PHASE: math_verify (Deterministic Stan Verification & Exact Benchmarks) ---")
  synth_1site <- generate_synthetic_monitoring(seed = SEED)
  sdata_det <- build_stan_data(
    synth_1site$y,
    p = life_history_params,
    use_param_uncertainty = 0L,
    fix_period = 1L,
    benchmark_n0 = 500.0,
    adult_take_per_year = 20.0,
    take_density_dependent = 1L
  )
  
  fit_det <- mod_unified$sample(
    data = sdata_det,
    seed = SEED,
    output_dir = tempdir(),
    sig_figs = 12,
    fixed_param = TRUE,
    init = list(make_unified_init(sdata_det, jitter = 0.0)),
    chains = 1,
    iter_sampling = 1,
    refresh = 0,
    show_messages = FALSE
  )
  on.exit(unlink(fit_det$output_files()), add = TRUE)
  
  draws_det  <- posterior::as_draws_df(fit_det$draws())
  ref_scls   <- as.numeric(draws_det[1, paste0("ref_scls[", 1:5, "]")])
  ref_totals <- as.numeric(draws_det[1, paste0("ane_ref_totals[", 1:5, "]")])
  ane_nest   <- as.numeric(draws_det$ane_nest[1])
  min_pf_det <- as.numeric(draws_det$min_cum_p_first[1])
  q_exact    <- c(
    draws_det$quota_adult[1],
    draws_det$quota_subadult[1],
    draws_det$quota_yearling[1],
    draws_det$quota_nest[1]
  )
  q_ceil <- round_up_quota(q_exact)
  
  fig3a_df <- data.frame(
    SCL = sdata_det$scl_grid,
    ANE = as.numeric(draws_det[1, paste0("ane_scl_curve[", seq_along(sdata_det$scl_grid), "]")])
  )
  write.csv(fig3a_df, file.path(OUT_DIR, "fig3a_ane_scl_curve.csv"), row.names = FALSE)
  
  fig3_ref_df <- data.frame(
    Class = 1:5,
    Fraction_Linf = sdata_det$ref_size_fracs,
    SCL = ref_scls,
    ANE = ref_totals,
    Forced_Threshold_SCL = life_history_params$mat_p * life_history_params$linf$mean
  )
  write.csv(fig3_ref_df, file.path(OUT_DIR, "fig3_ref_points.csv"), row.names = FALSE)
  
  fmt_pct <- ifelse((sdata_det$ref_size_fracs * 100) %% 1 == 0,
                    sprintf("%.0f", sdata_det$ref_size_fracs * 100),
                    sprintf("%.1f", sdata_det$ref_size_fracs * 100))
  wave_labels <- sprintf("%s%% Linf (%.1f cm SCL)", fmt_pct, ref_scls)
  
  horizon_p <- sdata_det$pathway_horizon
  wave_rows <- lapply(1:5, function(i) {
    w <- as.numeric(draws_det[1, paste0("ane_ref_waves[", i, ",", seq_len(horizon_p), "]")])
    cum_w <- cumsum(w)
    tot_w <- sum(w)
    data.frame(
      Size_Class = wave_labels[i],
      Year = seq_len(horizon_p),
      Annual_ANE = w,
      Relative_Arrival = if (max(w) > 0) w / max(w) else w,
      Cumulative_ANE = cum_w,
      Median_Year = which(cum_w >= 0.50 * tot_w)[1],
      Year_95pct = which(cum_w >= 0.95 * tot_w)[1],
      stringsAsFactors = FALSE
    )
  })
  fig3b_df <- bind_rows(wave_rows)
  write.csv(fig3b_df, file.path(OUT_DIR, "fig3b_ane_arrival_waves.csv"), row.names = FALSE)
  
  yrs <- 0:30
  fig4_df <- data.frame(
    Year = yrs,
    Status_quo = as.numeric(draws_det[1, paste0("bench_status_quo[", 1:31, "]")]),
    Take_only = as.numeric(draws_det[1, paste0("bench_take_only[", 1:31, "]")]),
    Parity_Adult = as.numeric(draws_det[1, paste0("bench_parity_adult[", 1:31, "]")]),
    Parity_Subadult = as.numeric(draws_det[1, paste0("bench_parity_subadult[", 1:31, "]")]),
    Parity_Yearling = as.numeric(draws_det[1, paste0("bench_parity_yearling[", 1:31, "]")]),
    Parity_Nest = as.numeric(draws_det[1, paste0("bench_parity_nest[", 1:31, "]")]),
    OneToOne_Nest = as.numeric(draws_det[1, paste0("bench_one_to_one_nest[", 1:31, "]")])
  )
  write.csv(fig4_df, file.path(OUT_DIR, "fig4_counterbalance_trajectories.csv"), row.names = FALSE)
  
  med_yrs <- c(
    fig3b_df$Median_Year[fig3b_df$Size_Class == wave_labels[5]][1] - 1L,
    fig3b_df$Median_Year[fig3b_df$Size_Class == wave_labels[3]][1],
    fig3b_df$Median_Year[fig3b_df$Size_Class == wave_labels[1]][1],
    fig3b_df$Median_Year[fig3b_df$Size_Class == wave_labels[1]][1] + 1L
  )
  y30 <- fig4_df[fig4_df$Year == 30, ]
  base_n30 <- y30$Status_quo
  table2_df <- data.frame(
    Life_stage = c("Mature Adult", "Large Subadult", "Yearling (25% Linf benchmark)", "Protected Beach Nest"),
    Mean_size_cm_SCL = c(sprintf("%.1f", ref_scls[5]), sprintf("%.1f", ref_scls[3]),
                         sprintf("%.1f", ref_scls[1]), sprintf("Clutch (%.1f eggs)", life_history_params$cs$mean)),
    Lag_years = med_yrs,
    Per_unit_ANE = round(c(ref_totals[5], ref_totals[3], ref_totals[1], ane_nest), 4),
    Raw_overstatement_fold = round(1.0 / c(ref_totals[5], ref_totals[3], ref_totals[1], ane_nest), 1),
    Parity_quota_exact = round(q_exact, 2),
    Parity_quota_rounded_up = q_ceil,
    Year30_parity_abundance = round(c(y30$Parity_Adult, y30$Parity_Subadult, y30$Parity_Yearling, y30$Parity_Nest), 1),
    Lag_deficit_adults = round(c(y30$Parity_Adult, y30$Parity_Subadult, y30$Parity_Yearling, y30$Parity_Nest) - base_n30, 1),
    Year30_1to1_abundance = round(c(base_n30, NA_real_, NA_real_, y30$OneToOne_Nest), 1),
    stringsAsFactors = FALSE
  )
  write.csv(table2_df, file.path(OUT_DIR, "table2_demographic_ledger.csv"), row.names = FALSE)
  
  expected_adult_ane <- with(life_history_params, phi_adult$mean * pf$mean / ri$mean)
  checks <- data.frame(
    Check = c(
      "Adult ANE analytic identity (phi_adult * pf / ri)",
      "Adult Give symmetry restores N0 = 500",
      "First-nesting cumulative probability = 1.0",
      "Exact nest quota matches Take_ANE / Nest_ANE"
    ),
    Observed = round(c(ref_totals[5], y30$Parity_Adult, min_pf_det, q_exact[4]), 6),
    Expected = round(c(expected_adult_ane, 500.0, 1.0, (20.0 * expected_adult_ane) / ane_nest), 6),
    Pass = c(
      abs(ref_totals[5] - expected_adult_ane) < 1e-6,
      abs(y30$Parity_Adult - 500.0) < 1e-6,
      abs(min_pf_det - 1.0) < 1e-6,
      abs(q_exact[4] - (20.0 * expected_adult_ane) / ane_nest) < 1e-6
    )
  )
  write.csv(checks, file.path(OUT_DIR, "math_verification_checks.csv"), row.names = FALSE)
  print(checks, row.names = FALSE)
  print(table2_df, row.names = FALSE)
  stopifnot(all(checks$Pass))
  
  # --- BUILT-IN VERIFICATION FOR EXTENSIONS 1-3 ---
  log_msg("Running built-in verification for Extensions 1-3 (Balanced DD, Multi-Stage D_i, K/Q-Ext)...")
  
  # Primary fit_det already uses Balanced DD (1L); run Constant Take (0L) for side-by-side comparison
  dd_take_only    <- fig4_df$Take_only
  dd_parity_adult <- fig4_df$Parity_Adult
  dd_parity_nest  <- fig4_df$Parity_Nest
  dd_1to1_nest    <- fig4_df$OneToOne_Nest
  
  sdata_const <- build_stan_data(
    synth_1site$y,
    p = life_history_params,
    use_param_uncertainty = 0L,
    fix_period = 1L,
    benchmark_n0 = 500.0,
    adult_take_per_year = 20.0,
    take_density_dependent = 0L
  )
  fit_const <- mod_unified$sample(
    data = sdata_const, seed = SEED, output_dir = tempdir(), sig_figs = 12,
    fixed_param = TRUE, init = list(make_unified_init(sdata_const, jitter = 0.0)),
    chains = 1, iter_sampling = 1, refresh = 0, show_messages = FALSE
  )
  on.exit(unlink(fit_const$output_files()), add = TRUE)
  draws_const <- posterior::as_draws_df(fit_const$draws())
  
  const_take_only   <- as.numeric(draws_const[1, paste0("bench_take_only[", 1:31, "]")])
  const_parity_nest <- as.numeric(draws_const[1, paste0("bench_parity_nest[", 1:31, "]")])
  const_1to1_nest   <- as.numeric(draws_const[1, paste0("bench_one_to_one_nest[", 1:31, "]")])
  
  take_ane_yr <- 20.0 * expected_adult_ane
  h_take_exp  <- take_ane_yr / 500.0
  exp_yr1_tk  <- 500.0 - take_ane_yr
  exp_yr30_tk <- 500.0 * (1.0 - h_take_exp)^30
  
  # Test B: Multi-stage Take with partial mortality D_i < 1
  # Example: 10 yearlings (D=0.30), 10 subadults (D=0.50), 10 adults (D=0.80)
  ms_counts <- c(10.0, 0.0, 10.0, 0.0, 10.0)
  ms_mort   <- c(0.30, 0.40, 0.50, 0.75, 0.80)
  sdata_ms <- build_stan_data(
    synth_1site$y,
    p = life_history_params,
    use_param_uncertainty = 0L,
    fix_period = 1L,
    benchmark_n0 = 500.0,
    adult_take_per_year = 20.0,
    stage_take_per_year = ms_counts,
    stage_mort_prob = ms_mort,
    take_density_dependent = 1L,
    carrying_capacity = 100.0,
    quasi_ext_threshold = 50.0
  )
  fit_ms <- mod_unified$sample(
    data = sdata_ms, seed = SEED, output_dir = tempdir(), sig_figs = 12,
    fixed_param = TRUE, init = list(make_unified_init(sdata_ms, jitter = 0.0)),
    chains = 1, iter_sampling = 1, refresh = 0, show_messages = FALSE
  )
  on.exit(unlink(fit_ms$output_files()), add = TRUE)
  draws_ms <- posterior::as_draws_df(fit_ms$draws())
  
  ms_pn      <- as.numeric(draws_ms[1, paste0("bench_parity_nest[", 1:31, "]")])
  ms_dyn_sq  <- as.numeric(draws_ms[1, paste0("dyn_status_quo[", 1:31, "]")])
  ms_qext_sq <- as.numeric(draws_ms$qext_dyn_sq[1])
  exp_ms_ane <- sum(ms_counts * ms_mort * ref_totals)
  obs_ms_ane <- as.numeric(draws_ms$quota_adult[1]) * expected_adult_ane
  
  ext_checks <- data.frame(
    Check = c(
      "Ext 1: DD Year 1 Take at N0=500 matches constant Take",
      "Ext 1: DD Year 30 Take_only matches exact 500*(1-h)^30",
      "Ext 1: DD Adult Give symmetry restores N0 = 500",
      "Ext 1: Balanced DD Parity_Nest never exceeds N0 = 500",
      "Ext 1: Balanced DD Parity_Nest preserves lag deficit (< 500)",
      "Ext 2: Multi-stage Take ANE matches sum(N_s * D_s * ANE_s)",
      "Ext 2: Multi-stage Parity_Nest never exceeds N0 = 500",
      "Ext 3: Carrying capacity K=100 caps dyn_status_quo",
      "Ext 3: Quasi-extinction indicator is valid binary {0, 1}"
    ),
    Observed = round(c(
      dd_take_only[2],
      dd_take_only[31],
      dd_parity_adult[31],
      max(dd_parity_nest),
      dd_parity_nest[31],
      obs_ms_ane,
      max(ms_pn),
      max(ms_dyn_sq[-1]),
      ms_qext_sq
    ), 6),
    Expected = round(c(
      exp_yr1_tk,
      exp_yr30_tk,
      500.0,
      500.0,
      dd_parity_nest[31],
      exp_ms_ane,
      500.0,
      min(100.0, max(ms_dyn_sq[-1])),
      ms_qext_sq
    ), 6),
    Pass = c(
      abs(dd_take_only[2] - exp_yr1_tk) < 1e-6,
      abs(dd_take_only[31] - exp_yr30_tk) < 1e-6,
      abs(dd_parity_adult[31] - 500.0) < 1e-6,
      max(dd_parity_nest) <= 500.0 + 1e-6,
      dd_parity_nest[31] < 500.0,
      abs(obs_ms_ane - exp_ms_ane) < 1e-6,
      max(ms_pn) <= 500.0 + 1e-6,
      max(ms_dyn_sq[-1]) <= 100.0 + 1e-6,
      ms_qext_sq %in% c(0, 1)
    )
  )
  write.csv(ext_checks, file.path(OUT_DIR, "math_verification_extended_checks.csv"), row.names = FALSE)
  print(ext_checks, row.names = FALSE)
  stopifnot(all(ext_checks$Pass))
  
  idx_cmp <- c(1, 2, 6, 11, 21, 31)
  dd_compare <- data.frame(
    Year               = yrs[idx_cmp],
    Const_TakeOnly     = round(const_take_only[idx_cmp], 2),
    DD_TakeOnly        = round(dd_take_only[idx_cmp], 2),
    Const_ParityNest   = round(const_parity_nest[idx_cmp], 2),
    DD_ParityNest      = round(dd_parity_nest[idx_cmp], 2),
    Const_1to1Nest     = round(const_1to1_nest[idx_cmp], 2),
    DD_1to1Nest        = round(dd_1to1_nest[idx_cmp], 2)
  )
  write.csv(dd_compare, file.path(OUT_DIR, "dd_vs_constant_comparison.csv"), row.names = FALSE)
  print(dd_compare, row.names = FALSE)
}

# ----------------------- PHASE 2: MARSS VERIFICATION --------------------------
if (RUN_PHASE %in% c("marss_verify", "all")) {
  log_msg("--- PHASE: marss_verify (Multi-Beach MARSS Trend Heterogeneity Check) ---")
  t_marss_start <- proc.time()[["elapsed"]]
  
  log_msg("MARSS [1/4]: Fitting pooled model to homogeneous beaches...")
  hom_data <- generate_synthetic_monitoring(r_vec = c(-0.06, -0.06), n0_vec = c(350, 150), seed = SEED + 11L)
  sd_hom <- build_stan_data(hom_data$y, use_param_uncertainty = 0L, fix_period = 1L)
  fit_hom <- mod_unified$sample(
    data = sd_hom,
    seed = SEED + 12L,
    output_dir = tempdir(),
    save_warmup = FALSE,
    init = function() make_unified_init(sd_hom, jitter = 0.05),
    chains = CHAINS, parallel_chains = CHAINS,
    iter_warmup = ITER_WARMUP, iter_sampling = ITER_SAMPLING,
    adapt_delta = ADAPT_DELTA, max_treedepth = MAX_TREEDEPTH,
    refresh = REFRESH, show_messages = TRUE
  )
  on.exit(unlink(fit_hom$output_files()), add = TRUE)
  
  log_msg("MARSS [2/4]: Fitting separate-trend model to homogeneous beaches...")
  res_hom <- run_marss_heterogeneity_check(hom_data$y, fit_hom, seed = SEED + 13L)
  res_hom$Scenario <- "Homogeneous_beaches (r = -0.06, -0.06)"
  
  log_msg("MARSS [3/4]: Fitting pooled model to divergent beaches...")
  div_data <- generate_synthetic_monitoring(r_vec = c(-0.08, 0.02), n0_vec = c(350, 150), seed = SEED + 21L)
  sd_div <- build_stan_data(div_data$y, use_param_uncertainty = 0L, fix_period = 1L)
  fit_div <- mod_unified$sample(
    data = sd_div,
    seed = SEED + 22L,
    output_dir = tempdir(),
    save_warmup = FALSE,
    init = function() make_unified_init(sd_div, jitter = 0.05),
    chains = CHAINS, parallel_chains = CHAINS,
    iter_warmup = ITER_WARMUP, iter_sampling = ITER_SAMPLING,
    adapt_delta = ADAPT_DELTA, max_treedepth = MAX_TREEDEPTH,
    refresh = REFRESH, show_messages = TRUE
  )
  on.exit(unlink(fit_div$output_files()), add = TRUE)
  
  log_msg("MARSS [4/4]: Fitting separate-trend model to divergent beaches...")
  res_div <- run_marss_heterogeneity_check(div_data$y, fit_div, seed = SEED + 23L)
  res_div$Scenario <- "Divergent_beaches (r = -0.08, +0.02)"
  
  marss_ver <- bind_rows(res_hom, res_div)
  write.csv(marss_ver, file.path(OUT_DIR, "marss_heterogeneity_verification.csv"), row.names = FALSE)
  print(marss_ver[, c("Scenario", "delta_elpd_loo", "se_delta_elpd", "prob_max_trend_diff_gt_tol",
                      "trend_heterogeneity_flag", "process_asynchrony_flag")])
  log_msg("MARSS verification completed in %.2f min.", (proc.time()[["elapsed"]] - t_marss_start) / 60)
}

# ----------------------- PHASE 3: FULL BASELINE FIT ---------------------------
if (RUN_PHASE %in% c("baseline", "all")) {
  log_msg("--- PHASE: baseline (Unified Stan Fit with Full Parameter Uncertainty) ---")
  synth_base <- generate_synthetic_monitoring(seed = SEED)
  sdata_base <- build_stan_data(
    synth_base$y,
    p = life_history_params,
    use_param_uncertainty = 1L,
    fix_period = 1L,
    benchmark_n0 = 500.0,
    adult_take_per_year = 20.0,
    take_density_dependent = 1L,
    carrying_capacity = 0.0,
    quasi_ext_threshold = 20.0
  )
  
  fit_base <- mod_unified$sample(
    data = sdata_base,
    seed = SEED + 100L,
    output_dir = tempdir(),
    save_warmup = FALSE,
    init = function() make_unified_init(sdata_base, jitter = 0.05),
    chains = CHAINS,
    parallel_chains = CHAINS,
    iter_warmup = ITER_WARMUP,
    iter_sampling = ITER_SAMPLING,
    adapt_delta = ADAPT_DELTA,
    max_treedepth = MAX_TREEDEPTH,
    refresh = REFRESH,
    show_messages = TRUE
  )
  on.exit(unlink(fit_base$output_files()), add = TRUE)
  
  marss_base <- run_marss_heterogeneity_check(synth_base$y, fit_base)
  write.csv(marss_base, file.path(OUT_DIR, "baseline_marss_diagnostic.csv"), row.names = FALSE)
  
  base_summary <- fit_base$summary(variables = c(
    "r", "sigma_proc", "terminal_nesters", "ane_adult", "ane_subadult",
    "ane_yearling", "ane_nest", "quota_subadult", "quota_yearling", "quota_nest",
    "min_cum_p_first"
  ))
  write.csv(base_summary, file.path(OUT_DIR, "baseline_posterior_summary.csv"), row.names = FALSE)
  
  # Extension 3: Quasi-extinction probabilities under primary Balanced DD (1L)
  qext_dd <- fit_base$summary(variables = c(
    "qext_dyn_sq", "qext_dyn_take", "qext_dyn_parity_adult", "qext_dyn_parity_nest"
  ))
  
  scl_mat <- fit_base$draws("ane_scl_curve", format = "draws_matrix")
  post_3a <- data.frame(
    SCL = sdata_base$scl_grid,
    ANE_median = apply(scl_mat, 2, median),
    ANE_lower95 = apply(scl_mat, 2, quantile, probs = 0.025),
    ANE_upper95 = apply(scl_mat, 2, quantile, probs = 0.975)
  )
  write.csv(post_3a, file.path(OUT_DIR, "baseline_ane_scl_posterior.csv"), row.names = FALSE)
  
  summarise_traj <- function(fit_obj, var_prefix) {
    m <- fit_obj$draws(var_prefix, format = "draws_matrix")
    data.frame(
      median = apply(m, 2, median),
      lower95 = apply(m, 2, quantile, probs = 0.025),
      upper95 = apply(m, 2, quantile, probs = 0.975)
    )
  }
  
  b_tk  <- summarise_traj(fit_base, "bench_take_only")
  b_sub <- summarise_traj(fit_base, "bench_parity_subadult")
  b_yr  <- summarise_traj(fit_base, "bench_parity_yearling")
  b_nst <- summarise_traj(fit_base, "bench_parity_nest")
  post_bench4 <- data.frame(
    Year = 0:30,
    Take_median = b_tk$median, Take_lower95 = b_tk$lower95, Take_upper95 = b_tk$upper95,
    Sub_median = b_sub$median, Sub_lower95 = b_sub$lower95, Sub_upper95 = b_sub$upper95,
    Yr_median = b_yr$median, Yr_lower95 = b_yr$lower95, Yr_upper95 = b_yr$upper95,
    Nest_median = b_nst$median, Nest_lower95 = b_nst$lower95, Nest_upper95 = b_nst$upper95
  )
  write.csv(post_bench4, file.path(OUT_DIR, "baseline_benchmark_trajectories_posterior.csv"), row.names = FALSE)
  
  d_sq  <- summarise_traj(fit_base, "dyn_status_quo")
  d_tk  <- summarise_traj(fit_base, "dyn_take_only")
  d_ad  <- summarise_traj(fit_base, "dyn_parity_adult")
  d_nst <- summarise_traj(fit_base, "dyn_parity_nest")
  post_dyn4 <- data.frame(
    Year = 0:30,
    SQ_median = d_sq$median, SQ_lower95 = d_sq$lower95, SQ_upper95 = d_sq$upper95,
    Take_median = d_tk$median, Take_lower95 = d_tk$lower95, Take_upper95 = d_tk$upper95,
    ParityAdult_median = d_ad$median, ParityAdult_lower95 = d_ad$lower95, ParityAdult_upper95 = d_ad$upper95,
    ParityNest_median = d_nst$median, ParityNest_lower95 = d_nst$lower95, ParityNest_upper95 = d_nst$upper95
  )
  write.csv(post_dyn4, file.path(OUT_DIR, "baseline_dynamic_trajectories_posterior.csv"), row.names = FALSE)
  print(base_summary)
  
  # --- CONSTANT TAKE SENSITIVITY COMPARISON (POSTERIOR DRAWS) ---
  log_msg("Evaluating constant Take/Give sensitivity on baseline posterior draws...")
  sdata_base_const <- sdata_base
  sdata_base_const$take_density_dependent <- 0L
  
  gq_base_const <- mod_unified$generate_quantities(
    fitted_params = fit_base,
    data = sdata_base_const,
    seed = SEED + 100L,
    parallel_chains = CHAINS,
    output_dir = tempdir()
  )
  on.exit(unlink(gq_base_const$output_files()), add = TRUE)
  
  d_tk_const  <- summarise_traj(gq_base_const, "dyn_take_only")
  d_ad_const  <- summarise_traj(gq_base_const, "dyn_parity_adult")
  d_nst_const <- summarise_traj(gq_base_const, "dyn_parity_nest")
  
  post_dyn_const <- data.frame(
    Year = 0:30,
    SQ_median = d_sq$median, SQ_lower95 = d_sq$lower95, SQ_upper95 = d_sq$upper95,
    Take_median = d_tk_const$median, Take_lower95 = d_tk_const$lower95, Take_upper95 = d_tk_const$upper95,
    ParityAdult_median = d_ad_const$median, ParityAdult_lower95 = d_ad_const$lower95, ParityAdult_upper95 = d_ad_const$upper95,
    ParityNest_median = d_nst_const$median, ParityNest_lower95 = d_nst_const$lower95, ParityNest_upper95 = d_nst_const$upper95
  )
  write.csv(post_dyn_const, file.path(OUT_DIR, "baseline_dynamic_trajectories_const_posterior.csv"), row.names = FALSE)
  
  qext_const <- gq_base_const$summary(variables = c(
    "qext_dyn_sq", "qext_dyn_take", "qext_dyn_parity_adult", "qext_dyn_parity_nest"
  ))
  qext_summary <- data.frame(
    Scenario = c("Status_quo", "Take_only", "Parity_Adult", "Parity_Nest"),
    Threshold_Ncrit = sdata_base$quasi_ext_threshold,
    Prob_Balanced_DD = round(qext_dd$mean, 4),
    Prob_Const = round(qext_const$mean, 4)
  )
  write.csv(qext_summary, file.path(OUT_DIR, "baseline_quasi_extinction_summary.csv"), row.names = FALSE)
  print(qext_summary, row.names = FALSE)
  
  idx_dyn <- c(1, 6, 11, 14, 21, 31) # Years 0, 5, 10, 13, 20, 30
  dyn_compare <- data.frame(
    Year                  = (0:30)[idx_dyn],
    SQ_med                = round(post_dyn4$SQ_median[idx_dyn], 2),
    DD_TakeOnly_med       = round(post_dyn4$Take_median[idx_dyn], 2),
    Const_TakeOnly_med    = round(post_dyn_const$Take_median[idx_dyn], 2),
    DD_ParityAdult_med    = round(post_dyn4$ParityAdult_median[idx_dyn], 2),
    Const_ParityAdult_med = round(post_dyn_const$ParityAdult_median[idx_dyn], 2),
    DD_ParityNest_med     = round(post_dyn4$ParityNest_median[idx_dyn], 2),
    Const_ParityNest_med  = round(post_dyn_const$ParityNest_median[idx_dyn], 2)
  )
  write.csv(dyn_compare, file.path(OUT_DIR, "baseline_dyn_dd_vs_constant.csv"), row.names = FALSE)
  print(dyn_compare, row.names = FALSE)
}

# ----------------------- PHASE 4: PARAMETER SENSITIVITY -----------------------
if (RUN_PHASE %in% c("sensitivity", "all")) {
  log_msg("--- PHASE: sensitivity (Symmetric Parameter Perturbation Tornado Outputs) ---")
  synth_1site <- generate_synthetic_monitoring(seed = SEED)
  eval_quota <- function(p_mod) {
    sd_mod <- build_stan_data(synth_1site$y, p = p_mod, use_param_uncertainty = 0L, fix_period = 1L)
    f <- mod_unified$sample(
      data = sd_mod, seed = SEED, output_dir = tempdir(), fixed_param = TRUE,
      init = list(make_unified_init(sd_mod, jitter = 0.0)),
      chains = 1, iter_sampling = 1,
      refresh = 0, show_messages = FALSE
    )
    on.exit(unlink(f$output_files()), add = TRUE)
    as.numeric(f$draws("quota_nest"))
  }
  
  base_q <- eval_quota(life_history_params)
  p0 <- life_history_params
  sens_specs <- list(
    list(label = "Juvenile survival (+/-10%)",  key = "phi_juv",   low = p0$phi_juv$mean * 0.9,         high = min(0.99, p0$phi_juv$mean * 1.1)),
    list(label = "Size at maturity (+/-1.5%)",  key = "theta_mat", low = p0$theta_mat$mean - 0.015,     high = min(0.985, p0$theta_mat$mean + 0.015)),
    list(label = "Maximum size (+/-10%)",       key = "linf",      low = p0$linf$mean * 0.9,            high = p0$linf$mean * 1.1),
    list(label = "Growth rate (+/-10%)",        key = "k",         low = p0$k$mean * 0.9,               high = p0$k$mean * 1.1),
    list(label = "Hatchling survival (+/-10%)", key = "phi_day1",  low = p0$phi_day1$mean * sqrt(0.9),  high = p0$phi_day1$mean * sqrt(1.1)),
    list(label = "Adult survival (+/-10%)",     key = "phi_adult", low = p0$phi_adult$mean * 0.9,       high = min(0.99, p0$phi_adult$mean * 1.1))
  )
  
  torn_rows <- lapply(sens_specs, function(sp) {
    p_low <- life_history_params
    p_high <- life_history_params
    if (sp$key == "phi_day1") {
      p_low$phi_day1$mean <- sp$low;   p_low$phi_day1_1$mean <- sp$low
      p_high$phi_day1$mean <- sp$high; p_high$phi_day1_1$mean <- sp$high
    } else {
      p_low[[sp$key]]$mean <- sp$low
      p_high[[sp$key]]$mean <- sp$high
    }
    q_low <- eval_quota(p_low)
    q_high <- eval_quota(p_high)
    data.frame(
      Parameter = sp$label,
      Baseline_quota = base_q,
      Low_param_quota = q_low,
      High_param_quota = q_high,
      Min_quota = min(q_low, q_high),
      Max_quota = max(q_low, q_high),
      stringsAsFactors = FALSE
    )
  })
  torn_df <- bind_rows(torn_rows)
  write.csv(torn_df, file.path(OUT_DIR, "figS1_tornado_sensitivity.csv"), row.names = FALSE)
  print(torn_df, row.names = FALSE)
}

# ----------------------- PHASE 5: MONITORING STRESS TESTS ---------------------
if (RUN_PHASE %in% c("stress_test", "all")) {
  log_msg("--- PHASE: stress_test (Parallel across %d workers x %d chains = %d cores) ---",
          N_WORKERS, CHAINS, N_WORKERS * CHAINS)
  
  old_csvs <- list.files(dirname(tempdir()), pattern = "^(ane_common_currency|marss_beach).*\\.csv$",
                         recursive = TRUE, full.names = TRUE)
  if (length(old_csvs) > 0L) unlink(old_csvs)
  
  degrade_y <- function(y_arr, family, level, seed) {
    set.seed(seed)
    out <- y_arr
    n_yrs <- dim(out)[1]
    if (family == "monthly") {
      n_tot <- length(out)
      n_drop <- round(n_tot * level / 100)
      if (n_drop > 0L) {
        drop_idx <- sample(seq_len(n_tot), n_drop)
        out[drop_idx] <- -999.0
      }
    } else if (family == "skipped") {
      start_yr <- sample.int(as.integer(level), 1L)
      keep_yrs <- seq(start_yr, n_yrs, by = as.integer(level))
      drop_yrs <- setdiff(seq_len(n_yrs), keep_yrs)
      if (length(drop_yrs) > 0L) out[drop_yrs, , ] <- -999.0
    } else if (family == "history") {
      out <- out[seq_len(as.integer(level)), , , drop = FALSE]
    }
    out
  }
  
  grids <- list(
    monthly = seq(0, 90, by = 10),
    skipped = 1:10,
    history = c(30, 25, 20, 15, 10, 5)
  )
  
  rep_sims <- lapply(seq_len(N_REPS), function(rep_i) {
    generate_synthetic_monitoring(seed = SEED + 10000L * rep_i)
  })
  
  tasks <- list()
  idx <- 0L
  for (rep_i in seq_len(N_REPS)) {
    for (fam in names(grids)) {
      for (lvl in grids[[fam]]) {
        idx <- idx + 1L
        tasks[[idx]] <- list(idx = idx, rep_i = rep_i, fam = fam, lvl = lvl)
      }
    }
  }
  total_runs <- length(tasks)
  
  ckpt_dir <- file.path(OUT_DIR, paste0("stress_checkpoints_", SPECIES_PRESET))
  if (!dir.exists(ckpt_dir)) dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)
  exe_path <- mod_unified$exe_file()
  
  t_stress_start <- proc.time()[["elapsed"]]
  cl <- parallel::makeCluster(N_WORKERS)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  
  parallel::clusterExport(
    cl,
    varlist = c("rep_sims", "degrade_y", "build_stan_data", "make_unified_init",
                "life_history_params", "beta_mom", "SEED", "CHAINS",
                "ITER_WARMUP", "ITER_SAMPLING", "ADAPT_DELTA", "MAX_TREEDEPTH",
                "SYNTH_R_TRUE", "ckpt_dir", "exe_path", "total_runs"),
    envir = environment()
  )
  
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({
      library(cmdstanr)
      library(posterior)
    })
    options(cmdstanr_warn_inits = FALSE)
    if (.Platform$OS.type == "windows") {
      tbb_dir <- file.path(cmdstanr::cmdstan_path(), "stan", "lib", "stan_math", "lib", "tbb")
      if (dir.exists(tbb_dir) && !grepl(tbb_dir, Sys.getenv("PATH"), fixed = TRUE)) {
        Sys.setenv(PATH = paste(tbb_dir, Sys.getenv("PATH"), sep = ";"))
      }
    }
    worker_mod <- cmdstanr::cmdstan_model("stan/ane_common_currency.stan", exe_file = exe_path)
    NULL
  })
  
  raw_rows <- parallel::parLapplyLB(cl, tasks, function(tk) {
    ckpt_file <- file.path(ckpt_dir, sprintf("task_%03d_%s_%s_rep%d.csv",
                                             tk$idx, tk$fam, tk$lvl, tk$rep_i))
    if (file.exists(ckpt_file)) {
      return(read.csv(ckpt_file, stringsAsFactors = FALSE))
    }
    
    sim_rep <- rep_sims[[tk$rep_i]]
    run_seed <- SEED + 10000L * tk$rep_i + match(tk$fam, c("monthly", "skipped", "history")) * 100L + as.integer(tk$lvl)
    y_deg <- degrade_y(sim_rep$y, tk$fam, tk$lvl, run_seed)
    end_yr <- dim(y_deg)[1]
    sdata_deg <- build_stan_data(y_deg, use_param_uncertainty = 0L, fix_period = 1L)
    
    fit_deg <- worker_mod$sample(
      data = sdata_deg,
      seed = run_seed,
      output_dir = tempdir(),
      save_warmup = FALSE,
      init = function() make_unified_init(sdata_deg, jitter = 0.05),
      chains = CHAINS,
      parallel_chains = CHAINS,
      iter_warmup = ITER_WARMUP,
      iter_sampling = ITER_SAMPLING,
      adapt_delta = ADAPT_DELTA,
      max_treedepth = MAX_TREEDEPTH,
      refresh = 0,
      show_messages = FALSE
    )
    on.exit(unlink(fit_deg$output_files()), add = TRUE)
    
    r_draws   <- as.numeric(fit_deg$draws("r", format = "draws_matrix"))
    nt_draws  <- as.numeric(fit_deg$draws("terminal_nesters", format = "draws_matrix"))
    nests_mat <- fit_deg$draws("total_nests_ts", format = "draws_matrix")
    diag_sum  <- fit_deg$summary(variables = c("r", "sigma_proc", "terminal_nesters", "total_nests_ts"))
    
    true_term  <- sim_rep$truth$True_Nesters[end_yr]
    true_nests <- sim_rep$truth$True_Annual_Nests[seq_len(end_yr)]
    pred_nests <- apply(nests_mat, 2, median)
    mape_nests <- median(abs(pred_nests - true_nests) / true_nests * 100)
    
    res <- data.frame(
      Scenario = tk$fam,
      Level = tk$lvl,
      Replicate = tk$rep_i,
      r_median = median(r_draws),
      r_lower95 = unname(quantile(r_draws, 0.025)),
      r_upper95 = unname(quantile(r_draws, 0.975)),
      r_bias = median(r_draws) - SYNTH_R_TRUE,
      r_covered = (quantile(r_draws, 0.025) <= SYNTH_R_TRUE) && (quantile(r_draws, 0.975) >= SYNTH_R_TRUE),
      Terminal_accuracy = max(0, 100 - 100 * abs(median(nt_draws) - true_term) / true_term),
      Terminal_covered = (quantile(nt_draws, 0.025) <= true_term) && (quantile(nt_draws, 0.975) >= true_term),
      Nest_accuracy = max(0, 100 - mape_nests),
      max_rhat = max(diag_sum$rhat, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    write.csv(res, ckpt_file, row.names = FALSE)
    res
  })
  
  parallel::stopCluster(cl)
  on.exit(NULL)
  
  stress_raw <- bind_rows(raw_rows)
  write.csv(stress_raw, file.path(OUT_DIR, "stress_test_raw_replicates.csv"), row.names = FALSE)
  
  stress_sum <- stress_raw %>%
    group_by(Scenario, Level) %>%
    summarise(
      n_reps = n(),
      r_median = mean(r_median),
      r_lower95 = mean(r_lower95),
      r_upper95 = mean(r_upper95),
      r_bias = mean(r_bias),
      r_RMSE = sqrt(mean(r_bias^2)),
      r_coverage = mean(r_covered),
      Terminal_accuracy = mean(Terminal_accuracy),
      Terminal_coverage = mean(Terminal_covered),
      Nest_accuracy = mean(Nest_accuracy),
      max_rhat = max(max_rhat),
      .groups = "drop"
    )
  write.csv(stress_sum, file.path(OUT_DIR, "tableS1_stress_test_summary.csv"), row.names = FALSE)
  log_msg("Parallel stress test (%d fits) completed in %.1f min.",
          total_runs, (proc.time()[["elapsed"]] - t_stress_start) / 60)
}

# --------------------------- PROVENANCE MANIFEST ------------------------------
active_params <- names(Filter(function(x) is.list(x) && x$sd > 0, life_history_params))
point_params  <- names(Filter(function(x) is.list(x) && x$sd == 0, life_history_params))
manifest <- c(
  paste0("timestamp_local=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("R_version=", getRversion()),
  paste0("cmdstan_version=", as.character(cmdstanr::cmdstan_version())),
  paste0("species_preset=", SPECIES_PRESET),
  paste0("run_phase=", RUN_PHASE),
  paste0("seed=", SEED),
  paste0("chains=", CHAINS),
  paste0("iter_warmup=", ITER_WARMUP),
  paste0("iter_sampling=", ITER_SAMPLING),
  paste0("stress_replicates=", N_REPS),
  paste0("distributional_params_sd_gt_0=", paste(active_params, collapse = ",")),
  paste0("point_params_fixed=", paste(point_params, collapse = ","))
)
writeLines(manifest, file.path(OUT_DIR, "run_manifest.txt"), useBytes = TRUE)
log_msg("Unified Stan analysis phase '%s' complete. Outputs saved in: %s", RUN_PHASE, OUT_DIR)
