# ==============================================================================
# R/03_benchmark_gam_loglinear.R
# Compare Unified Stan State-Space Model vs. Cyclic Seasonal GAM vs. Log-Linear
# across all 390 stress-test datasets (no Stan re-run required).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(mgcv)
  library(ggplot2)
  library(patchwork)
})

OUT_DIR          <- Sys.getenv("OUT_DIR", unset = "outputs_unified_stan")
SEED             <- 20261026L
N_REPS           <- 15L
SYNTH_N_YEARS    <- 30L
SYNTH_R_TRUE     <- -0.060
SYNTH_N0         <- 500
SYNTH_COHORT_AMP <- 0.22
SYNTH_PROC_SD    <- 0.025
SYNTH_OBS_SD     <- 0.20

# Leatherback parameters matching 01_run_unified_analysis.R
p <- list(
  cf = list(mean = 5.5),
  ri = list(mean = 3.06)
)

generate_synthetic_monitoring <- function(seed) {
  set.seed(seed)
  season_shape <- exp(1.8 * cos(2 * pi * (1:12 - 4) / 12))
  monthly_prop <- season_shape / sum(season_shape)
  
  y_arr <- array(-999.0, dim = c(SYNTH_N_YEARS, 12L, 1L))
  yr_idx <- 0:(SYNTH_N_YEARS - 1L)
  log_nesters <- log(SYNTH_N0) + SYNTH_R_TRUE * yr_idx +
    SYNTH_COHORT_AMP * sin(2 * pi * yr_idx / p$ri$mean + 0.35) +
    cumsum(rnorm(SYNTH_N_YEARS, 0, SYNTH_PROC_SD))
  true_nesters <- exp(log_nesters)
  true_nests   <- true_nesters * p$cf$mean
  
  for (t in seq_len(SYNTH_N_YEARS)) {
    mu_m  <- true_nests[t] * monthly_prop
    obs_m <- rlnorm(12L, meanlog = log(pmax(mu_m, 1e-6)), sdlog = SYNTH_OBS_SD)
    y_arr[t, , 1L] <- log(obs_m)
  }
  
  truth <- data.frame(
    Year_Idx          = seq_len(SYNTH_N_YEARS),
    True_Nesters      = true_nesters,
    True_Annual_Nests = true_nests
  )
  list(y = y_arr, truth = truth)
}

degrade_y <- function(y_arr, family, level, seed) {
  set.seed(seed)
  out   <- y_arr
  n_yrs <- dim(out)[1]
  if (family == "monthly") {
    n_tot  <- length(out)
    n_drop <- round(n_tot * level / 100)
    if (n_drop > 0L) out[sample(seq_len(n_tot), n_drop)] <- -999.0
  } else if (family == "skipped") {
    keep_yrs <- seq(1L, n_yrs, by = as.integer(level))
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

# --- 1. Fit Log-Linear Regression & Cyclic Seasonal GAM ---
rows <- list()
k <- 0L

for (rep_i in seq_len(N_REPS)) {
  sim_rep <- rep_sims[[rep_i]]
  for (fam in names(grids)) {
    for (lvl in grids[[fam]]) {
      run_seed <- SEED + 10000L * rep_i +
        match(fam, c("monthly", "skipped", "history")) * 100L + as.integer(lvl)
      y_deg  <- degrade_y(sim_rep$y, fam, lvl, run_seed)
      end_yr <- dim(y_deg)[1]
      
      true_term  <- sim_rep$truth$True_Nesters[end_yr]
      true_nests <- sim_rep$truth$True_Annual_Nests[seq_len(end_yr)]
      
      df_m <- expand.grid(Year_Idx = seq_len(end_yr), Month = 1:12)
      df_m$log_obs <- as.vector(y_deg[, , 1L])
      df_obs <- df_m %>% filter(log_obs > -900.0) %>% mutate(obs_nests = exp(log_obs))
      
      # Log-Linear Regression on observed annual sums
      df_ann <- df_obs %>%
        group_by(Year_Idx) %>%
        summarise(ann_nests = sum(obs_nests), .groups = "drop")
      
      lm_fit        <- lm(log(ann_nests) ~ Year_Idx, data = df_ann)
      lm_r          <- unname(coef(lm_fit)[["Year_Idx"]])
      lm_pred_nests <- exp(predict(lm_fit, newdata = data.frame(Year_Idx = seq_len(end_yr))))
      lm_term_est   <- lm_pred_nests[end_yr] / p$cf$mean
      lm_term_acc   <- max(0, 100 - 100 * abs(lm_term_est - true_term) / true_term)
      lm_nest_acc   <- max(0, 100 - median(abs(lm_pred_nests - true_nests) / true_nests * 100))
      
      k <- k + 1L
      rows[[k]] <- data.frame(
        Method = "Log-Linear (lm)", Scenario = fam, Level = lvl, Replicate = rep_i,
        r_bias = lm_r - SYNTH_R_TRUE, Terminal_accuracy = lm_term_acc, Nest_accuracy = lm_nest_acc
      )
      
      # Cyclic Seasonal GAM (mgcv)
      n_obs_yrs <- length(unique(df_obs$Year_Idx))
      k_yr      <- min(8L, n_obs_yrs)
      n_obs_m   <- length(unique(df_obs$Month))
      k_mo      <- max(4L, min(10L, n_obs_m))
      
      gam_r <- NA_real_; gam_term_acc <- NA_real_; gam_nest_acc <- NA_real_
      gam_fit <- tryCatch(
        mgcv::gam(
          log_obs ~ s(Year_Idx, k = k_yr) + s(Month, bs = "cc", k = k_mo),
          data = df_obs, knots = list(Month = c(0.5, 12.5)), method = "REML"
        ),
        error = function(e) NULL
      )
      
      if (!is.null(gam_fit)) {
        full_grid <- expand.grid(Year_Idx = seq_len(end_yr), Month = 1:12)
        full_grid$pred_nests <- exp(as.numeric(predict(gam_fit, newdata = full_grid)) + 0.5 * gam_fit$sig2)
        gam_ann <- full_grid %>%
          group_by(Year_Idx) %>%
          summarise(pred_nests = sum(pred_nests), .groups = "drop") %>%
          arrange(Year_Idx)
        
        gam_r        <- unname(coef(lm(log(pred_nests) ~ Year_Idx, data = gam_ann))[["Year_Idx"]])
        gam_term_est <- gam_ann$pred_nests[end_yr] / p$cf$mean
        gam_term_acc <- max(0, 100 - 100 * abs(gam_term_est - true_term) / true_term)
        gam_nest_acc <- max(0, 100 - median(abs(gam_ann$pred_nests - true_nests) / true_nests * 100))
      }
      
      k <- k + 1L
      rows[[k]] <- data.frame(
        Method = "Cyclic GAM (mgcv)", Scenario = fam, Level = lvl, Replicate = rep_i,
        r_bias = gam_r - SYNTH_R_TRUE, Terminal_accuracy = gam_term_acc, Nest_accuracy = gam_nest_acc
      )
    }
  }
}

# --- 2. Load Saved Stan Replicates & Combine ---
stan_raw <- read.csv(file.path(OUT_DIR, "stress_test_raw_replicates.csv"), stringsAsFactors = FALSE) %>%
  transmute(
    Method = "Bayesian State-Space (Stan)",
    Scenario, Level, Replicate, r_bias, Terminal_accuracy, Nest_accuracy
  )

all_raw <- bind_rows(stan_raw, bind_rows(rows)) %>%
  mutate(
    Method = factor(Method, levels = c("Bayesian State-Space (Stan)", "Cyclic GAM (mgcv)", "Log-Linear (lm)")),
    pass_both = (abs(r_bias) <= 0.010) & (Terminal_accuracy >= 90)
  )

summary_df <- all_raw %>%
  group_by(Method, Scenario, Level) %>%
  summarise(
    Joint_Reliability = mean(pass_both, na.rm = TRUE),
    Mean_Term_Acc     = mean(Terminal_accuracy, na.rm = TRUE),
    Mean_Abs_r_Bias   = mean(abs(r_bias), na.rm = TRUE),
    .groups = "drop"
  )

write.csv(summary_df, file.path(OUT_DIR, "benchmark_stan_vs_lm_gam.csv"), row.names = FALSE)

# --- 3. Plot 3-Method Comparison & Display in Plot Viewer ---
scen_titles <- c(
  monthly = "Random Monthly Loss",
  skipped = "Skipped Monitoring Years",
  history = "Shortened Monitoring History"
)
x_labs <- c(
  monthly = "Monthly observations removed (%)",
  skipped = "Monitoring interval (years)",
  history = "Monitoring duration (years)"
)
method_cols <- c(
  "Bayesian State-Space (Stan)" = "#1b7837",
  "Cyclic GAM (mgcv)"           = "#2166ac",
  "Log-Linear (lm)"             = "#d95f02"
)

theme_comp <- theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.text = element_text(color = "black", size = 10.5),
    axis.title = element_text(color = "black", size = 11),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 11)
  )

make_top <- function(sc, show_y = FALSE) {
  d <- summary_df %>%
    filter(Scenario == sc) %>%
    mutate(Lvl = if (sc == "history") factor(Level, levels = sort(unique(Level), decreasing = TRUE))
           else factor(Level, levels = sort(unique(Level))))
  ggplot(d, aes(x = Lvl, y = Joint_Reliability, color = Method, group = Method)) +
    geom_line(linewidth = 0.95) +
    geom_point(size = 2.4) +
    scale_color_manual(values = method_cols) +
    coord_cartesian(ylim = c(0, 1.05)) +
    labs(
      title = scen_titles[[sc]],
      x = NULL,
      y = if (show_y) expression("Joint reliability (" * italic(N)[T] >= "90% & |" * italic(r) ~ "bias|" <= "0.01)") else NULL
    ) +
    theme_comp +
    theme(axis.text.y = if (show_y) element_text() else element_blank(),
          axis.ticks.y = if (show_y) element_line() else element_blank())
}

make_bot <- function(sc, show_y = FALSE) {
  d <- summary_df %>%
    filter(Scenario == sc) %>%
    mutate(Lvl = if (sc == "history") factor(Level, levels = sort(unique(Level), decreasing = TRUE))
           else factor(Level, levels = sort(unique(Level))))
  ggplot(d, aes(x = Lvl, y = Mean_Term_Acc, color = Method, group = Method)) +
    geom_hline(yintercept = 90, linetype = "dashed", color = "grey50", linewidth = 0.5) +
    geom_line(linewidth = 0.95) +
    geom_point(size = 2.4) +
    scale_color_manual(values = method_cols) +
    coord_cartesian(ylim = c(0, 102)) +
    labs(
      x = x_labs[[sc]],
      y = if (show_y) expression("Mean" ~ italic(N)[T] ~ "accuracy (%)") else NULL
    ) +
    theme_comp +
    theme(axis.text.y = if (show_y) element_text() else element_blank(),
          axis.ticks.y = if (show_y) element_line() else element_blank())
}

p_comp <- wrap_plots(
  make_top("monthly", TRUE), make_top("skipped", FALSE), make_top("history", FALSE),
  make_bot("monthly", TRUE), make_bot("skipped", FALSE), make_bot("history", FALSE),
  ncol = 3
) +
  plot_layout(widths = c(10, 10, 6), guides = "collect") &
  theme(legend.position = "bottom")

# Display in R / RStudio Plot Viewer and save PNG
print(p_comp)
ggsave(file.path(OUT_DIR, "Figure_S2_Method_Comparison.png"), p_comp, width = 12.0, height = 6.5, dpi = 300)