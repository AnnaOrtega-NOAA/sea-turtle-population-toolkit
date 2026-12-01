# ==============================================================================
# R/02_generate_figures_tables.R
# Generate Publication Figures (Fig 2, Fig 3, Fig 4, Fig S1) from Stan Outputs
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

OUT_DIR <- Sys.getenv("OUT_DIR", unset = "outputs_unified_stan")
if (!dir.exists(OUT_DIR)) stop("Output directory not found: ", OUT_DIR)

theme_pub <- theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    axis.text = element_text(color = "black", size = 11),
    axis.title = element_text(color = "black", size = 12),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11.5),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    legend.position = "right"
  )

# ------------------------- FIGURE 2: STRESS TESTS -----------------------------
f_raw <- file.path(OUT_DIR, "stress_test_raw_replicates.csv")
if (file.exists(f_raw)) {
  raw <- read.csv(f_raw, stringsAsFactors = FALSE)
  scen_titles <- c(
    monthly = "Random\nMonthly Loss",
    skipped = "Skipped\nMonitoring Years",
    history = "Shortened\nMonitoring History"
  )
  x_labs <- c(
    monthly = "Monthly observations removed (%)",
    skipped = "Monitoring interval (years)",
    history = "Monitoring\nduration (years)"
  )
  
  pass_df <- raw %>%
    mutate(
      pass_r    = abs(r_bias) <= 0.010,
      pass_term = Terminal_accuracy >= 90,
      pass_nest = Nest_accuracy >= 90,
      pass_both = pass_r & pass_term
    ) %>%
    group_by(Scenario, Level) %>%
    summarise(
      Trend_Pass = 100 * mean(pass_r),
      Term_Pass  = 100 * mean(pass_term),
      Nest_Pass  = 100 * mean(pass_nest),
      Both_Pass  = 100 * mean(pass_both),
      .groups = "drop"
    )
  
  theme_fig2 <- theme_classic(base_size = 14.5, base_family = "sans") +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.65),
      axis.ticks = element_line(color = "black", linewidth = 0.55),
      axis.text = element_text(color = "black", size = 13),
      axis.title = element_text(color = "black", size = 13.5),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14.5, lineheight = 0.95, margin = margin(b = 8)),
      plot.margin = margin(t = 6, r = 12, b = 6, l = 6)
    )
  
  y_exprs <- c(
    "Nest_Pass"  = expression("Nest accuracy" >= "90%"),
    "Term_Pass"  = expression(italic(N)[T] ~ "accuracy" >= "90%"),
    "Trend_Pass" = expression("|" * italic(r) ~ "bias|" <= 0.01)
  )
  
  make_tile_clean <- function(sc, show_y = FALSE) {
    d <- pass_df %>%
      filter(Scenario == sc) %>%
      select(Level, Trend_Pass, Term_Pass, Nest_Pass) %>%
      pivot_longer(-Level, names_to = "Criterion", values_to = "Pct") %>%
      mutate(
        Criterion = factor(Criterion, levels = c("Nest_Pass", "Term_Pass", "Trend_Pass")),
        Lvl = if (sc == "history") factor(Level, levels = sort(unique(Level), decreasing = TRUE))
        else factor(Level, levels = sort(unique(Level)))
      )
    
    ggplot(d, aes(x = Lvl, y = Criterion, fill = Pct)) +
      geom_tile(color = "white", linewidth = 0.6) +
      geom_text(aes(label = sprintf("%.0f", Pct)),
                size = 3.8, fontface = "bold", family = "sans",
                color = ifelse(d$Pct < 58, "white", "black")) +
      scale_x_discrete(expand = expansion(add = 0.6)) +
      scale_y_discrete(labels = y_exprs) +
      scale_fill_viridis_c(option = "viridis", begin = 0.15, end = 0.88, alpha = 0.82,
                           limits = c(0, 100), name = "Replicates (%)") +
      labs(title = scen_titles[[sc]], x = NULL, y = NULL) +
      theme_fig2 +
      theme(
        axis.line = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = if (show_y) element_text(color = "black", size = 13.5) else element_blank(),
        axis.ticks.y = if (show_y) element_line() else element_blank()
      )
  }
  
  make_curve_clean <- function(sc, show_y = FALSE) {
    d <- pass_df %>%
      filter(Scenario == sc) %>%
      mutate(Lvl = if (sc == "history") factor(Level, levels = sort(unique(Level), decreasing = TRUE))
             else factor(Level, levels = sort(unique(Level))))
    
    ggplot(d, aes(x = Lvl, y = Both_Pass / 100, group = 1)) +
      geom_line(color = "#3b528b", linewidth = 0.95) +
      geom_point(aes(fill = Both_Pass), shape = 21, size = 3.8, color = "black", stroke = 0.7) +
      scale_x_discrete(expand = expansion(add = 0.6)) +
      scale_y_continuous(breaks = seq(0, 1, by = 0.25),
                         labels = if (show_y) waiver() else NULL) +
      scale_fill_viridis_c(option = "viridis", begin = 0.15, end = 0.88, alpha = 0.82,
                           limits = c(0, 100), guide = "none") +
      coord_cartesian(ylim = c(0, 1.05)) +
      labs(
        x = x_labs[[sc]],
        y = if (show_y) expression(atop(
          atop("Proportion of replicates", "with" ~ italic(N)[T] ~ "accuracy" >= "90%"),
          atop("and |" * italic(r) ~ "bias|" <= 0.01, "")
        )) else NULL
      ) +
      theme_fig2 +
      theme(axis.title.y = element_text(size = 26, margin = margin(r = -28)))
  }
  
  p_fig2 <- wrap_plots(
    make_tile_clean("monthly", TRUE),
    make_tile_clean("skipped", FALSE),
    make_tile_clean("history", FALSE),
    make_curve_clean("monthly", TRUE),
    make_curve_clean("skipped", FALSE),
    make_curve_clean("history", FALSE),
    ncol = 3
  ) +
    plot_layout(widths = c(10, 10, 6), heights = c(1.0, 1.0), guides = "collect") &
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 13.5, face = "bold", vjust = 0.8),
      legend.text = element_text(size = 12.5),
      legend.key.width = unit(1.8, "cm"),
      legend.key.height = unit(0.4, "cm")
    )
  
  ggsave(file.path(OUT_DIR, "Figure_2_Stress_Test.png"), p_fig2, width = 12.0, height = 6.6, dpi = 300)
}

# ------------------- FIGURE 3: STAGE ANE & ARRIVAL WAVES ----------------------
f_3a <- file.path(OUT_DIR, "fig3a_ane_scl_curve.csv")
f_3r <- file.path(OUT_DIR, "fig3_ref_points.csv")
f_3b <- file.path(OUT_DIR, "fig3b_ane_arrival_waves.csv")

if (file.exists(f_3a) && file.exists(f_3r) && file.exists(f_3b)) {
  df_3a <- read.csv(f_3a, stringsAsFactors = FALSE)
  df_3r <- read.csv(f_3r, stringsAsFactors = FALSE)
  df_3b <- read.csv(f_3b, stringsAsFactors = FALSE)
  
  # Muted viridis (begin = 0.15, end = 0.85) so 99% Linf stays crisp on white
  pal5 <- c("#463480", "#31668e", "#21918c", "#38b977", "#9bd93c")
  df_3r$Class_Factor <- factor(df_3r$Class)
  wave_levels <- unique(df_3b$Size_Class)
  df_3b$Size_Class <- factor(df_3b$Size_Class, levels = wave_levels)
  
  f_3a_post <- file.path(OUT_DIR, "baseline_ane_scl_posterior.csv")
  p3a <- ggplot(df_3a, aes(x = SCL, y = ANE))
  if (file.exists(f_3a_post)) {
    df_3ap <- read.csv(f_3a_post, stringsAsFactors = FALSE)
    p3a <- p3a + geom_ribbon(data = df_3ap, aes(x = SCL, ymin = ANE_lower95, ymax = ANE_upper95),
                             inherit.aes = FALSE, fill = "grey78", alpha = 0.5)
  }
  p3a <- p3a +
    geom_vline(xintercept = df_3r$Forced_Threshold_SCL[1], linetype = "dashed", color = "grey45") +
    geom_line(color = "grey35", linewidth = 0.9) +
    geom_point(data = df_3r, aes(x = SCL, y = ANE, fill = Class_Factor),
               shape = 21, size = 3.8, color = "black", stroke = 0.8) +
    scale_fill_manual(values = pal5, guide = "none") +
    labs(x = "Straight Carapace Length (cm SCL)", y = "Annual Nester Equivalents (ANE)") +
    theme_pub
  
  p3b <- ggplot(df_3b %>% filter(Year <= 20),
                aes(x = Year, y = Relative_Arrival, color = Size_Class, fill = Size_Class)) +
    geom_line(linewidth = 0.95) +
    geom_point(shape = 21, size = 2.4, color = "black", stroke = 0.6) +
    scale_color_manual(values = pal5, name = NULL) +
    scale_fill_manual(values = pal5, name = NULL) +
    labs(x = "Years post-impact or intervention", y = "Relative annual arrival (fraction of peak)") +
    theme_pub
  
  p_fig3 <- (p3a | p3b) + plot_layout(widths = c(1, 1.45)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 12))
  
  ggsave(file.path(OUT_DIR, "Figure_3_Demographics.png"), p_fig3, width = 10.5, height = 4.4, dpi = 300)
}

# ------------------- FIGURE 4: COUNTER-BALANCE LEDGER -------------------------
f_4 <- file.path(OUT_DIR, "fig4_counterbalance_trajectories.csv")
f_t2 <- file.path(OUT_DIR, "table2_demographic_ledger.csv")
if (file.exists(f_4) && file.exists(f_t2)) {
  tr <- read.csv(f_4, stringsAsFactors = FALSE)
  t2 <- read.csv(f_t2, stringsAsFactors = FALSE)
  
  y30 <- tr[tr$Year == max(tr$Year), ]
  q_sub <- t2$Parity_quota_rounded_up[2]
  q_yr  <- t2$Parity_quota_rounded_up[3]
  q_nst <- t2$Parity_quota_rounded_up[4]
  
  pal4 <- c("#463480", "#31668e", "#21918c", "#38b977")
  
  labels_df <- data.frame(
    Year = 30.4,
    y = c(
      y30$Parity_Adult,
      y30$Parity_Subadult,
      y30$Parity_Yearling,
      y30$Parity_Nest,
      y30$OneToOne_Nest + 2.5,
      y30$Take_only - 2.5
    ),
    label = c(
      "+20 Adults/yr (500 nesters; Net-Zero)",
      sprintf("+%d Subadults/yr (%.0f nesters; %+.0f)", q_sub, y30$Parity_Subadult, y30$Parity_Subadult - 500),
      sprintf("+%d Yearlings/yr (%.0f nesters; %+.0f)", q_yr, y30$Parity_Yearling, y30$Parity_Yearling - 500),
      sprintf("+%d Nests/yr (%.0f nesters; %+.0f)", q_nst, y30$Parity_Nest, y30$Parity_Nest - 500),
      sprintf("1:1 Policy: +20 Nests/yr (drops to %.0f)", y30$OneToOne_Nest),
      sprintf("Unmitigated Take (-20/yr; drops to %.0f)", y30$Take_only)
    ),
    color = c(pal4, "grey45", "black"),
    stringsAsFactors = FALSE
  )
  
  p_fig4 <- ggplot(tr, aes(x = Year)) +
    geom_ribbon(aes(ymin = Take_only, ymax = Parity_Adult), fill = "#d9f0d3", alpha = 0.45) +
    geom_line(aes(y = Take_only), linetype = "longdash", color = "black", linewidth = 0.9) +
    geom_line(aes(y = OneToOne_Nest), linetype = "dotted", color = "grey45", linewidth = 0.85) +
    geom_line(aes(y = Parity_Nest), color = pal4[4], linewidth = 1.0) +
    geom_line(aes(y = Parity_Yearling), color = pal4[3], linewidth = 1.0) +
    geom_line(aes(y = Parity_Subadult), color = pal4[2], linewidth = 1.0) +
    geom_line(aes(y = Parity_Adult), color = pal4[1], linewidth = 1.05) +
    geom_text(data = labels_df, aes(x = Year, y = y, label = label),
              color = labels_df$color, hjust = 0, fontface = "bold", size = 3.2) +
    scale_x_continuous(breaks = seq(0, 30, by = 5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(350, 500, by = 50)) +
    coord_cartesian(xlim = c(0, 30), ylim = c(345, 515), clip = "off") +
    labs(x = "Years post-implementation", y = "Annual nesting females") +
    theme_pub +
    theme(plot.margin = margin(t = 12, r = 195, b = 10, l = 10))
  
  ggsave(file.path(OUT_DIR, "Figure_4_Counter_Balance.png"), p_fig4, width = 10.5, height = 5.6, dpi = 300)
}

# ------------------- FIGURE S1: TORNADO SENSITIVITY ---------------------------
f_s1 <- file.path(OUT_DIR, "figS1_tornado_sensitivity.csv")
if (file.exists(f_s1)) {
  s1 <- read.csv(f_s1, stringsAsFactors = FALSE)
  s1$Span <- s1$Max_quota - s1$Min_quota
  s1 <- s1 %>% arrange(Span)
  s1$Parameter <- factor(s1$Parameter, levels = s1$Parameter)
  base_q <- s1$Baseline_quota[1]
  # Muted viridis (begin = 0.12, end = 0.82) so top-bar endpoint labels are legible on white
  pal6 <- c("#472a7a", "#3a548c", "#2a788e", "#1f9a8a", "#3bbb75", "#86d549")
  
  p_s1 <- ggplot(s1, aes(y = Parameter)) +
    geom_vline(xintercept = base_q, linetype = "dashed", color = "grey35", linewidth = 0.7) +
    geom_segment(aes(x = Min_quota, xend = Max_quota, yend = Parameter, color = Parameter), linewidth = 3.4) +
    geom_point(aes(x = Min_quota, color = Parameter), size = 4.5) +
    geom_point(aes(x = Max_quota, color = Parameter), size = 4.5) +
    geom_text(aes(x = Min_quota, label = round(Min_quota)), hjust = 1.35, fontface = "bold", size = 3.4, color = pal6) +
    geom_text(aes(x = Max_quota, label = round(Max_quota)), hjust = -0.35, fontface = "bold", size = 3.4, color = pal6) +
    annotate("text", x = base_q, y = nrow(s1) + 0.55,
             label = sprintf("Baseline: %.1f (%d rounded)", base_q, ceiling(base_q)),
             fontface = "bold", size = 3.6) +
    scale_color_manual(values = pal6, guide = "none") +
    scale_x_continuous(limits = c(0, max(s1$Max_quota) * 1.15), expand = c(0.02, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.8, 0.9))) +
    labs(x = "Compensatory quota (nests/year under symmetric parameter perturbation)", y = NULL) +
    theme_pub
  
  ggsave(file.path(OUT_DIR, "Figure_S1_Sensitivity.png"), p_s1, width = 9.0, height = 5.4, dpi = 300)
}

cat("All available publication figures generated in:", OUT_DIR, "\n")
