# ==============================================================================
# app-v7.R — Sea Turtle Population Toolkit (Guided Decision Edition)
#
# A Shiny app for moving from nesting records to:
#   1. Unified Bayesian state-space & Fourier trend/abundance estimation (Stan)
#   2. Multi-beach MARSS trend-heterogeneity diagnostics (Bayesian LOO)
#   3. Annual Nester Equivalents (ANE) for stage-specific Take & Give
#   4. Counterfactual PVA projections with Extensions 1–3:
#      - Balanced density-dependent Take & Give (N_t / N_0 scaling)
#      - Multi-stage Take with stage-specific mortality D_i
#      - Carrying capacity ceiling (K) & quasi-extinction risk (N_crit)
#
# Start here:
#   1. Open this file in RStudio
#   2. Click "Run App"
# ==============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(cmdstanr)
  library(posterior)
  library(loo)
  library(mvtnorm)
  library(truncnorm)
})

options(cmdstanr_warn_inits = FALSE)

# =====================================================================
# HYBRID STAN MODEL LOADER & EMBEDDED SOURCES
# =====================================================================

.stan_models_env <- new.env(parent = emptyenv())

# =====================================================================
# LOCKED 508 HIGH-CONTRAST ACCESSIBLE THEME (UI CSS + GGPLOT2 THEME)
# =====================================================================

APP_THEME <- list(
  bg = "#ffffff", card = "#ffffff", text = "#000000", muted = "#262626",
  primary = "#0044cc", accent = "#b30000", border = "#000000",
  soft_bg = "#eef4ff", soft_border = "#0044cc",
  font_body = "Arial, Helvetica, sans-serif",
  font_head = "Arial, Helvetica, sans-serif",
  radius = "6px",
  palette = c("#0044cc", "#b30000", "#006622", "#884400", "#660099", "#000000")
)

build_aesthetic_css <- function() {
  a <- APP_THEME
  btn_text <- "#ffffff"
  shadow <- "0 2px 10px rgba(15,23,42,0.05)"
  sprintf("
    body { background: %s !important; color: %s !important; font-family: %s !important; }
    .ux-brand { border-bottom-color: %s !important; }
    .ux-brand p, .ux-version, .ux-lead, .ux-muted, .help-block { color: %s !important; }
    .ux-section h2, .ux-welcome h2, h1, h2, h3, h4, h5 { font-family: %s !important; color: %s !important; }
    .ux-panel, .card, .nav-tabs .nav-link.active { background: %s !important; color: %s !important; border-color: %s !important; border-radius: %s !important; box-shadow: %s; }
    .ux-footer, .dev-workspace { border-top-color: %s !important; }
    .ux-nav button { border-bottom-color: %s !important; color: %s !important; }
    .ux-nav button[aria-current='step'] { color: %s !important; border-bottom-color: %s !important; font-weight: 600; }
    .ux-note { border-left-color: %s !important; color: %s !important; }
    .ux-info { color: %s !important; }
    .ux-card-target { background: %s !important; border-color: %s !important; border-radius: %s !important; color: %s !important; }
    .btn-primary { background-color: %s !important; border-color: %s !important; color: %s !important; }
    .btn-outline-primary { color: %s !important; border-color: %s !important; }
    .btn-outline-primary:hover { background-color: %s !important; color: %s !important; }
    .btn-link { color: %s !important; text-decoration: underline; }
    .form-control, .form-select, .selectize-input { background-color: %s !important; color: %s !important; border-color: %s !important; }
    .table { color: %s !important; }
    .popover, .popover-body { background-color: %s !important; color: %s !important; border-color: %s !important; }
    details summary { color: %s !important; cursor: pointer; }
    :focus-visible { outline: 3px solid %s !important; outline-offset: 2px !important; }
    .skip-link { position: absolute; left: -9999px; top: 8px; z-index: 9999; padding: 8px 14px; background: %s; color: %s; border-radius: 6px; font-weight: 600; }
    .skip-link:focus { left: 16px; }
  ",
          a$bg, a$text, a$font_body,
          a$border,
          a$muted,
          a$font_head, a$text,
          a$card, a$text, a$border, a$radius, shadow,
          a$border,
          a$border, a$muted,
          a$primary, a$primary,
          a$primary, a$muted,
          a$primary,
          a$soft_bg, a$soft_border, a$radius, a$text,
          a$primary, a$primary, btn_text,
          a$primary, a$primary,
          a$primary, btn_text,
          a$primary,
          a$card, a$text, a$border,
          a$text,
          a$card, a$text, a$border,
          a$primary,
          a$primary,
          a$primary, btn_text
  )
}

# =====================================================================
# SPECIES REFERENCE PRESETS & SOURCE CITATIONS
# =====================================================================

SPECIES_PRESET_LIBRARY <- list(
  generic = list(
    label = "General sea turtle — use if you only have nest counts",
    short_label = "General sea turtle",
    cf = 4.0, ri = 3.0, pf = 0.65, linf = 100.0, k = 0.15, t0 = -0.50,
    lmat = 90.0, sig_mat = 4.50, pj = 0.82, pa = 0.90,
    eggs = 100.0, em_1 = 0.75, syr1 = 0.10, threat_len = 90.0,
    sources = list(
      cf = c("Provisional default", "Archetypal sea turtle baseline (4.0 nests/female/season)"),
      ri = c("Provisional default", "Archetypal sea turtle baseline (3.0 yr remigration interval)"),
      pf = c("Provisional default", "Archetypal sea turtle baseline (65% female)"),
      linf = c("Provisional default", "Archetypal sea turtle baseline (100 cm SCL)"),
      k = c("Provisional default", "Archetypal sea turtle baseline (0.15 yr^-1)"),
      t0 = c("Provisional default", "Archetypal sea turtle baseline (-0.50 yr)"),
      lmat = c("Provisional default", "Archetypal sea turtle baseline (90 cm SCL)"),
      sig_mat = c("Provisional default", "Archetypal sea turtle baseline (4.5 cm)"),
      pj = c("Provisional default", "Archetypal sea turtle baseline (0.82/yr)"),
      pa = c("Provisional default", "Archetypal sea turtle baseline (0.90/yr)"),
      eggs = c("Provisional default", "Archetypal sea turtle baseline (100 eggs/nest)"),
      em_1 = c("Provisional default", "Archetypal sea turtle baseline (75% emergence)"),
      syr1 = c("Provisional default", "Archetypal sea turtle baseline (10% first-year survival)")
    )
  ),
  wp_leatherback = list(
    label = "Western Pacific leatherback (Dermochelys coriacea)",
    short_label = "W. Pacific leatherback",
    cf = 5.5, ri = 3.06, pf = 0.73, linf = 142.7, k = 0.2262, t0 = -0.17,
    lmat = 139.1325, sig_mat = 6.3399, pj = 0.81, pa = 0.893,
    eggs = 77.9, em_1 = 0.70, syr1 = 0.0625, threat_len = 141.3,
    sources = list(
      cf = c("Published", "Tapilatu et al. (2013); Western Pacific leatherback"),
      ri = c("Published", "Lontoh (2014); Western Pacific leatherback foragers"),
      pf = c("Published", "Benson et al. (2011); Pacific leatherback foraging habitat"),
      linf = c("Published", "Jones et al. (2011); Global leatherback VBGF"),
      k = c("Published", "Jones et al. (2011); Global leatherback VBGF"),
      t0 = c("Published", "Jones et al. (2011); Global leatherback VBGF"),
      lmat = c("Published", "Jones et al. (2011); Siders et al. (2023) (97.5% Linf)"),
      sig_mat = c("Published", "Siders et al. (2023); first-nesting logistic scale"),
      pj = c("Published", "Jones et al. (2012); Pacific leatherback assessment"),
      pa = c("Published", "Dutton et al. (2005); St. Croix adult survival"),
      eggs = c("Published", "Tapilatu & Tiwari (2007); Western Pacific leatherback"),
      em_1 = c("Illustrative", "Framework baseline protected emergence (70%)"),
      syr1 = c("Published", "Spotila et al. (1996); 0.25 x 0.25 first-year survival")
    )
  ),
  np_loggerhead = list(
    label = "North Pacific loggerhead (Caretta caretta)",
    short_label = "N. Pacific loggerhead",
    cf = 4.6, ri = 3.3, pf = 0.65, linf = 92.5, k = 0.095, t0 = -1.80,
    lmat = 83.0, sig_mat = 4.0, pj = 0.80, pa = 0.89,
    eggs = 115.0, em_1 = 0.75, syr1 = 0.08, threat_len = 83.0,
    sources = list(
      cf = c("Published", "Martin et al. (2020a, 2020b); North Pacific loggerhead"),
      ri = c("Published", "Martin et al. (2020a, 2020b); North Pacific loggerhead"),
      pf = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      linf = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      k = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      t0 = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      lmat = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      sig_mat = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      pj = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      pa = c("Published", "Martin et al. (2020a, 2020b); Siders et al. (2023)"),
      eggs = c("Published", "Martin et al. (2020a, 2020b); ~115-118 eggs/nest"),
      em_1 = c("Provisional default", "Standard protected emergence (75%)"),
      syr1 = c("Published", "Martin et al. (2020a, 2020b); ~0.08 first-year survival")
    )
  ),
  nwa_loggerhead = list(
    label = "Northwest Atlantic loggerhead (Caretta caretta — Northern RU)",
    short_label = "NW Atlantic loggerhead",
    cf = 4.3, ri = 2.67, pf = 0.65, linf = 98.0, k = 0.095, t0 = -1.50,
    lmat = 90.5, sig_mat = 4.5, pj = 0.75, pa = 0.87,
    eggs = 108.0, em_1 = 0.70, syr1 = 0.08, threat_len = 90.5,
    sources = list(
      cf = c("Published", "Shamblin et al. (2017) in NMFS/USFWS (2023) 5-Yr Review (4.3-4.6)"),
      ri = c("Published", "Shamblin et al. (2021) in NMFS/USFWS (2023) 5-Yr Review (2.67 yr)"),
      pf = c("Provisional default", "Archetypal female proportion (0.65)"),
      linf = c("Provisional default", "Anchored above 90.5 cm mean SSM (Avens et al. 2015)"),
      k = c("Provisional default", "Loggerhead growth rate approximation (0.095/yr)"),
      t0 = c("Provisional default", "Growth age offset approximation (-1.50 yr)"),
      lmat = c("Published", "Avens et al. (2015) in NMFS/USFWS (2023) 5-Yr Review (90.5 cm SCL)"),
      sig_mat = c("Provisional default", "Maturation transition width approximation (4.5 cm)"),
      pj = c("Published", "NRC (2010); North Atlantic oceanic juvenile survival (0.64-0.81)"),
      pa = c("Published", "Pfaller et al. (2013, 2018) in NMFS/USFWS (2023) 5-Yr Review (0.87)"),
      eggs = c("Published", "Eskew (2012) & Lasala et al. (2013) in 2023 5-Yr Review (102.4-114.7)"),
      em_1 = c("Published", "Holbrook et al. (2019) in 2023 5-Yr Review (69.9% emergence)"),
      syr1 = c("Provisional default", "Loggerhead first-year survival approximation (0.08)")
    )
  ),
  hi_green = list(
    label = "Hawaiian green turtle (Chelonia mydas — Central North Pacific)",
    short_label = "Hawaiian green turtle",
    cf = 4.0, ri = 3.97, pf = 0.65, linf = 96.0, k = 0.09, t0 = -0.50,
    lmat = 88.0, sig_mat = 4.5, pj = 0.824, pa = 0.929,
    eggs = 104.0, em_1 = 0.708, syr1 = 0.10, threat_len = 90.7,
    sources = list(
      cf = c("Published", "Niethammer et al. (1997) & Balazs et al. (2015) in Piacenza et al. (2019)"),
      ri = c("Published", "Piacenza et al. (2019) (1 / 0.2519 breeding prob = 3.97 yr; Balazs 2015 = 4 yr)"),
      pf = c("Provisional default", "Archetypal female proportion (0.65)"),
      linf = c("Provisional default", "Anchored to Balazs et al. (2015) mean adult SCL 90.7 cm (max 106 cm)"),
      k = c("Provisional default", "Aligned to ~30 yr ASM in Zug et al. (2002) / Piacenza et al. (2019)"),
      t0 = c("Provisional default", "Growth age offset approximation (-0.50 yr)"),
      lmat = c("Provisional default", "Anchored near Balazs et al. (2015) nesting SCL (90.7 cm)"),
      sig_mat = c("Provisional default", "Maturation transition width approximation (4.5 cm)"),
      pj = c("Published", "Piacenza et al. (2019); neritic juvenile survival (0.824/yr)"),
      pa = c("Published", "Piacenza et al. (2019); adult survival (0.929/yr)"),
      eggs = c("Published", "Balazs et al. (2015) in Summers et al. (2017) Table 2 (104 eggs)"),
      em_1 = c("Published", "Balazs et al. (2015) in Summers et al. (2017) Table 2 (70.8% emergence)"),
      syr1 = c("Provisional default", "Archetypal first-year survival (0.10)")
    )
  ),
  cnmi_green = list(
    label = "CNMI green turtle (Chelonia mydas — Central West Pacific)",
    short_label = "CNMI green turtle",
    cf = 7.0, ri = 4.6, pf = 0.65, linf = 100.0, k = 0.10, t0 = -0.50,
    lmat = 92.0, sig_mat = 4.5, pj = 0.82, pa = 0.90,
    eggs = 93.5, em_1 = 0.696, syr1 = 0.10, threat_len = 95.6,
    sources = list(
      cf = c("Published", "Summers et al. (2017) Frontiers in Marine Science (7.0 +/- 1.3)"),
      ri = c("Published", "Summers et al. (2017) Frontiers in Marine Science (4.6 +/- 1.3 yr)"),
      pf = c("Provisional default", "Archetypal female proportion (0.65)"),
      linf = c("Provisional default", "Anchored to Summers et al. (2017) mean adult SCL 95.6 cm (max 103.6)"),
      k = c("Provisional default", "Green turtle growth approximation (0.10/yr)"),
      t0 = c("Provisional default", "Growth age offset approximation (-0.50 yr)"),
      lmat = c("Provisional default", "Anchored near Summers et al. (2017) nesting SCL (95.6 cm)"),
      sig_mat = c("Provisional default", "Maturation transition width approximation (4.5 cm)"),
      pj = c("Provisional default", "Archetypal juvenile survival (0.82/yr)"),
      pa = c("Provisional default", "Archetypal adult survival (0.90/yr)"),
      eggs = c("Published", "Summers et al. (2017) Table 2 (93.5 +/- 21.4 eggs)"),
      em_1 = c("Published", "Summers et al. (2017) Table 2 (69.6% emergence)"),
      syr1 = c("Provisional default", "Archetypal first-year survival (0.10)")
    )
  ),
  hi_hawksbill = list(
    label = "Hawaiian hawksbill (Eretmochelys imbricata)",
    short_label = "Hawaiian hawksbill",
    cf = 2.7, ri = 3.0, pf = 0.65, linf = 86.0, k = 0.12, t0 = -0.50,
    lmat = 78.0, sig_mat = 4.0, pj = 0.80, pa = 0.94,
    eggs = 168.9, em_1 = 0.725, syr1 = 0.08, threat_len = 81.8,
    sources = list(
      cf = c("Published", "Gaos et al. (2021) Frontiers in Marine Science (2.7 +/- 1.3)"),
      ri = c("Published", "Gaos et al. (2021) (modal 2-3 yr; mean 4.3 yr skewed by missed surveys)"),
      pf = c("Provisional default", "Archetypal female proportion (0.65)"),
      linf = c("Provisional default", "Anchored to Gaos et al. (2021) mean adult SCL 81.8 cm (max 99 cm)"),
      k = c("Provisional default", "Hawksbill growth approximation (0.12/yr)"),
      t0 = c("Provisional default", "Growth age offset approximation (-0.50 yr)"),
      lmat = c("Provisional default", "Anchored near Gaos et al. (2021) adult SCL (81.8 cm)"),
      sig_mat = c("Provisional default", "Maturation transition width approximation (4.0 cm)"),
      pj = c("Provisional default", "Archetypal juvenile survival (0.80/yr)"),
      pa = c("Published", "NMFS & USFWS (1998) Recovery Plan (Antiguan cohort range 0.92-0.98)"),
      eggs = c("Published", "Gaos et al. (2021) Table 1 (168.9 eggs)"),
      em_1 = c("Published", "Gaos et al. (2021) Table 1 (72.5% hatching success)"),
      syr1 = c("Provisional default", "First-year survival approximation (0.08)")
    )
  ),
  gom_kemps = list(
    label = "Gulf of Mexico Kemp's ridley (Lepidochelys kempii)",
    short_label = "GOM Kemp's ridley",
    cf = 2.0, ri = 2.0, pf = 0.65, linf = 65.9, k = 0.25, t0 = -0.25,
    lmat = 61.0, sig_mat = 3.0, pj = 0.80, pa = 0.85,
    eggs = 100.0, em_1 = 0.75, syr1 = 0.08, threat_len = 62.0,
    sources = list(
      cf = c("Published", "Avens et al. (2017) PLOS ONE (~2 clutches/yr)"),
      ri = c("Published", "Avens et al. (2017) PLOS ONE (~2 yr historical; ~3.5 yr in 2014-2016)"),
      pf = c("Provisional default", "Archetypal female proportion (0.65)"),
      linf = c("Published", "Avens et al. (2017) PLOS ONE (GOM VBGF Linf = 65.9 cm SCL)"),
      k = c("Published", "Avens et al. (2017) PLOS ONE (GOM VBGF k = 0.25/yr)"),
      t0 = c("Provisional default", "Growth age offset approximation (-0.25 yr)"),
      lmat = c("Published", "Avens et al. (2017) PLOS ONE (logistic SSM = 61.0 cm SCL)"),
      sig_mat = c("Provisional default", "Approximated from rapprochement SSM range 53.3-68.3 cm"),
      pj = c("Provisional default", "Archetypal juvenile survival (0.80/yr)"),
      pa = c("Provisional default", "Reflects shorter reproductive longevity noted in Avens et al. (2017)"),
      eggs = c("Provisional default", "Standard Kemp's ridley clutch size (~100 eggs)"),
      em_1 = c("Provisional default", "Standard protected emergence (75%)"),
      syr1 = c("Provisional default", "First-year survival approximation (0.08)")
    )
  ),
  olive_ridley = list(
    label = "Olive ridley (Lepidochelys olivacea)",
    short_label = "Olive ridley",
    cf = 2.0, ri = 2.0, pf = 0.65, linf = 68.0, k = 0.20, t0 = -0.25,
    lmat = 62.0, sig_mat = 3.0, pj = 0.80, pa = 0.85,
    eggs = 105.0, em_1 = 0.70, syr1 = 0.08, threat_len = 62.0,
    sources = list(
      cf = c("Published", "Pritchard & Plotkin (1995) in NMFS/USFWS (2014) 5-Yr Review (mean 2/yr)"),
      ri = c("Published", "NMFS/USFWS (2014) 5-Yr Review & NOAA (2023) BiOp (~2 yr; range 1-8 yr)"),
      pf = c("Provisional default", "Archetypal female proportion (0.65)"),
      linf = c("Provisional default", "Congener approximation (wild growth unknown in 2014 5-Yr Review)"),
      k = c("Provisional default", "Aligned to ~13 yr median ASM (Zug et al. 2006 in 2014 5-Yr Review)"),
      t0 = c("Provisional default", "Growth age offset approximation (-0.25 yr)"),
      lmat = c("Provisional default", "Congener maturity size approximation (62.0 cm)"),
      sig_mat = c("Provisional default", "Maturation transition width approximation (3.0 cm)"),
      pj = c("Provisional default", "Archetypal juvenile survival (survival lacking in 2014 5-Yr Review)"),
      pa = c("Provisional default", "Archetypal adult survival approximation (0.85/yr)"),
      eggs = c("Published", "Pritchard & Plotkin (1995) in NMFS/USFWS (2014) 5-Yr Review (100-110)"),
      em_1 = c("Provisional default", "Standard protected emergence (70%)"),
      syr1 = c("Provisional default", "First-year survival approximation (0.08)")
    )
  ),
  aus_flatback = list(
    label = "Australian flatback (Natator depressus — CCL units)",
    short_label = "Australian flatback",
    cf = 3.0, ri = 2.5, pf = 0.65, linf = 89.2, k = 0.185, t0 = -0.35,
    lmat = 84.9, sig_mat = 4.0, pj = 0.82, pa = 0.90,
    eggs = 50.0, em_1 = 0.75, syr1 = 0.10, threat_len = 85.0,
    sources = list(
      cf = c("Provisional default", "Flatback clutch frequency approximation (3.0/yr)"),
      ri = c("Provisional default", "Flatback remigration interval approximation (2.5 yr)"),
      pf = c("Provisional default", "Archetypal female proportion (0.65)"),
      linf = c("Published", "Turner et al. (2022) PLOS ONE / PMC9299290 (89.2 cm CCL)"),
      k = c("Published", "Turner et al. (2022) PLOS ONE / PMC9299290 (0.185/yr)"),
      t0 = c("Provisional default", "Growth age offset approximation (-0.35 yr)"),
      lmat = c("Published", "Turner et al. (2022) PLOS ONE / PMC9299290 (mean SSM = 84.9 cm CCL)"),
      sig_mat = c("Provisional default", "Approximated from SSM range 76.1-94.0 cm CCL"),
      pj = c("Provisional default", "Archetypal juvenile survival (0.82/yr)"),
      pa = c("Provisional default", "Archetypal adult survival (0.90/yr)"),
      eggs = c("Provisional default", "Flatback clutch size approximation (~50 large eggs/nest)"),
      em_1 = c("Provisional default", "Standard protected emergence (75%)"),
      syr1 = c("Provisional default", "Archetypal first-year survival (0.10)")
    )
  )
)

get_plot_theme <- function() {
  a <- APP_THEME
  theme_minimal(base_size = 12) + theme(
    plot.background = element_rect(fill = a$card, color = NA),
    panel.background = element_rect(fill = a$card, color = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = a$border, linewidth = 0.35),
    text = element_text(color = a$text, family = "sans"),
    axis.text = element_text(color = a$muted),
    axis.title = element_text(color = a$text, face = "bold"),
    strip.background = element_rect(fill = a$soft_bg, color = NA),
    strip.text = element_text(color = a$text, face = "bold"),
    legend.background = element_rect(fill = a$card, color = NA),
    legend.key = element_rect(fill = a$card, color = NA)
  )
}


ANE_UNIFIED_STAN_SRC <- '
// =============================================================================
// stan/ane_common_currency.stan
// Unified Bayesian Common-Currency Model for Sea Turtle Assessment & Accounting
// =============================================================================

functions {
  real vbgf_age(real len, real linf, real k, real t0) {
    return t0 - log1p(-len / linf) / k;
  }

  real vbgf_length(real age, real linf, real k, real t0) {
    real raw = linf * (1.0 - exp(-k * (age - t0)));
    return fmax(0.0, fmin(raw, linf));
  }

  real p_transition(real len, real lmat, real sig_mat, real mat_p, real linf) {
    if (len >= mat_p * linf) return 1.0;
    return inv_logit((len - lmat) / sig_mat);
  }

  vector calc_demographic_pathway_full(
    real start_len, int horizon, real linf, real k, real t0,
    real lmat, real sig_mat, real mat_p, real phi_juv, real phi_adult,
    real pf, real ri
  ) {
    vector[horizon + 1] out = rep_vector(0.0, horizon + 1);
    if (start_len >= mat_p * linf) {
      out[1] = phi_adult * pf / ri;
      out[horizon + 1] = 1.0;
      return out;
    }

    real age0 = vbgf_age(start_len, linf, k, t0);
    real prod_not_nested = 1.0;
    real cum_surv = 1.0;
    real sum_p_first = 0.0;

    for (h in 1:horizon) {
      real age_h = age0 + (h - 1);
      real len_h = fmin(vbgf_length(age_h, linf, k, t0), mat_p * linf);
      real p_tr = p_transition(len_h, lmat, sig_mat, mat_p, linf);
      real p_first = p_tr * prod_not_nested;
      prod_not_nested *= (1.0 - p_tr);
      sum_p_first += p_first;

      real phi_h = (1.0 - p_tr) * phi_juv + p_tr * phi_adult;
      cum_surv *= phi_h;
      out[h] = cum_surv * p_first * pf / ri;
    }
    out[horizon + 1] = sum_p_first;
    return out;
  }

  real draw_shifted_lognormal(real mean_val, real sd_val, real shift, real z, int active) {
    if (active == 0 || sd_val <= 0.0) return mean_val;
    real m = mean_val - shift;
    real sig2 = log1p(square(sd_val / m));
    real sig = sqrt(sig2);
    real mu = log(m) - 0.5 * sig2;
    return shift + exp(mu + sig * z);
  }
}

data {
  int<lower=2> n_years;
  int<lower=1> n_months;
  int<lower=1> n_sites;
  array[n_years, n_months, n_sites] real y;
  int<lower=0> n_obs_total;

  int<lower=0, upper=1> fix_period;
  real eta0_mean;
  real<lower=0> eta0_sd;
  real<lower=0> period_mean;
  real<lower=0> period_sd;
  real<lower=0> beta_sd;
  real<lower=0> sigma_X_scale;
  real<lower=0> sigma_y_scale;
  real<lower=0> sigma_proc_scale;
  real<lower=0> site_a_sd;

  int<lower=0, upper=1> use_param_uncertainty;
  real<lower=1> cf_mean;         real<lower=0> cf_sd;
  real<lower=0> cs_mean;         real<lower=0> cs_sd;
  real<lower=1> ri_mean;         real<lower=0> ri_sd;
  real<lower=0> linf_mean;       real<lower=0> linf_sd;
  real<lower=0> k_mean;          real<lower=0> k_sd;
  real t0_mean;                  real<lower=0> t0_sd;

  real<lower=0, upper=1> theta_mat_mean;
  int<lower=0, upper=1> theta_mat_active;
  real<lower=0> theta_mat_alpha;
  real<lower=0> theta_mat_beta;

  real<lower=0> sig_mat_mean;    real<lower=0> sig_mat_sd;
  real<lower=0, upper=1> mat_p;

  real<lower=0, upper=1> phi_day1_mean;
  int<lower=0, upper=1> phi_day1_active;
  real<lower=0> phi_day1_alpha;
  real<lower=0> phi_day1_beta;

  real<lower=0, upper=1> phi_day1_1_mean;
  int<lower=0, upper=1> phi_day1_1_active;
  real<lower=0> phi_day1_1_alpha;
  real<lower=0> phi_day1_1_beta;

  real<lower=0, upper=1> phi_juv_mean;
  int<lower=0, upper=1> phi_juv_active;
  real<lower=0> phi_juv_alpha;
  real<lower=0> phi_juv_beta;

  real<lower=0, upper=1> phi_adult_mean;
  int<lower=0, upper=1> phi_adult_active;
  real<lower=0> phi_adult_alpha;
  real<lower=0> phi_adult_beta;

  real<lower=0, upper=1> pf_mean;
  int<lower=0, upper=1> pf_active;
  real<lower=0> pf_alpha;
  real<lower=0> pf_beta;

  real<lower=0, upper=1> em_0_mean;
  int<lower=0, upper=1> em_0_active;
  real<lower=0> em_0_alpha;
  real<lower=0> em_0_beta;

  real<lower=0, upper=1> lift_mean;
  int<lower=0, upper=1> lift_active;
  real<lower=0> lift_alpha;
  real<lower=0> lift_beta;

  int<lower=1> pathway_horizon;
  int<lower=1> proj_horizon;
  int<lower=1> n_scl_grid;
  vector<lower=0>[n_scl_grid] scl_grid;
  int<lower=1> n_ref_sizes;
  vector<lower=0, upper=1>[n_ref_sizes] ref_size_fracs;

  real<lower=0> adult_take_per_year;
  vector<lower=0>[n_ref_sizes] stage_take_per_year;
  vector<lower=0, upper=1>[n_ref_sizes] stage_mort_prob;
  real<lower=0> benchmark_n0;
  int<lower=0, upper=1> take_density_dependent;
  real<lower=0> carrying_capacity;
  real<lower=0> quasi_ext_threshold;
}

parameters {
  real eta0;
  real<lower=-1.0, upper=1.0> r;
  real<lower=1e-6, upper=1.0> sigma_proc;
  vector<lower=-6.0, upper=6.0>[n_years - 1] z_proc;
  vector[n_sites > 1 ? n_sites - 1 : 0] a_free;

  vector[n_sites] beta_cos;
  vector[n_sites] beta_sin;
  vector<lower=4.0, upper=24.0>[n_sites] period_free;
  vector<lower=1e-6, upper=2.0>[n_sites] sigma_tot;
  vector<lower=0.01, upper=0.99>[n_sites] rho_proc;

  real<lower=1.0> raw_cf;
  real z_cs;
  real z_ri;
  real z_linf;
  real z_k;
  real z_t0;
  real z_sig_mat;

  real<lower=0, upper=1> raw_theta_mat;
  real<lower=0, upper=1> raw_phi_day1;
  real<lower=0, upper=1> raw_phi_day1_1;
  real<lower=0, upper=1> raw_phi_juv;
  real<lower=0, upper=1> raw_phi_adult;
  real<lower=0, upper=1> raw_pf;
  real<lower=0, upper=1> raw_em_0;
  real<lower=0, upper=1> raw_lift;
}

transformed parameters {
  real cf = (use_param_uncertainty == 1 && cf_sd > 0.0) ? raw_cf : cf_mean;
  real cs = draw_shifted_lognormal(cs_mean, cs_sd, 0.0, z_cs, use_param_uncertainty);
  real ri = draw_shifted_lognormal(ri_mean, ri_sd, 1.0, z_ri, use_param_uncertainty);
  real linf = draw_shifted_lognormal(linf_mean, linf_sd, 0.0, z_linf, use_param_uncertainty);
  real k = draw_shifted_lognormal(k_mean, k_sd, 0.0, z_k, use_param_uncertainty);
  real t0 = t0_mean + use_param_uncertainty * t0_sd * z_t0;
  real sig_mat = draw_shifted_lognormal(sig_mat_mean, sig_mat_sd, 0.0, z_sig_mat, use_param_uncertainty);

  real theta_mat = (use_param_uncertainty == 1 && theta_mat_active == 1) ? raw_theta_mat : theta_mat_mean;
  real lmat = theta_mat * linf;
  real phi_day1 = (use_param_uncertainty == 1 && phi_day1_active == 1) ? raw_phi_day1 : phi_day1_mean;
  real phi_day1_1 = (use_param_uncertainty == 1 && phi_day1_1_active == 1) ? raw_phi_day1_1 : phi_day1_1_mean;
  real phi_year1 = phi_day1 * phi_day1_1;
  real phi_juv = (use_param_uncertainty == 1 && phi_juv_active == 1) ? raw_phi_juv : phi_juv_mean;
  real phi_adult = (use_param_uncertainty == 1 && phi_adult_active == 1) ? raw_phi_adult : phi_adult_mean;
  real pf = (use_param_uncertainty == 1 && pf_active == 1) ? raw_pf : pf_mean;

  real em_0 = (use_param_uncertainty == 1 && em_0_active == 1) ? raw_em_0 : em_0_mean;
  real lift_frac = (use_param_uncertainty == 1 && lift_active == 1) ? raw_lift : lift_mean;
  real em_1 = em_0 + lift_frac * (1.0 - em_0);

  vector[n_sites] period = (fix_period == 1) ? rep_vector(period_mean, n_sites) : period_free;
  vector[n_sites] sigma_X = sqrt(rho_proc) .* sigma_tot;
  vector[n_sites] sigma_y = sqrt(1.0 - rho_proc) .* sigma_tot;

  vector[n_sites] a;
  a[1] = 0.0;
  if (n_sites > 1) {
    for (k_idx in 2:n_sites) a[k_idx] = a_free[k_idx - 1];
  }

  vector[n_years] eta;
  eta[1] = eta0;
  for (t in 2:n_years) {
    eta[t] = eta[t - 1] + r + sigma_proc * z_proc[t - 1];
  }

  array[n_years, n_sites] vector[n_months] mu_log_nests;
  for (t in 1:n_years) {
    for (k_idx in 1:n_sites) {
      vector[n_months] s_tmk;
      for (m in 1:n_months) {
        real tau = (t - 1) * n_months + m;
        real angle = 2.0 * pi() * tau / period[k_idx];
        s_tmk[m] = beta_cos[k_idx] * cos(angle) + beta_sin[k_idx] * sin(angle);
      }
      mu_log_nests[t, k_idx] = eta[t] + a[k_idx] + log(cf) + log_softmax(s_tmk) - 0.5 * square(sigma_X[k_idx]);
    }
  }
}

model {
  eta0 ~ normal(eta0_mean, eta0_sd);
  r ~ normal(0.0, 0.25);
  sigma_proc ~ normal(0.0, sigma_proc_scale);
  z_proc ~ std_normal();
  if (n_sites > 1) a_free ~ normal(0.0, site_a_sd);

  period_free ~ normal(period_mean, period_sd);
  beta_cos ~ normal(0.0, beta_sd);
  beta_sin ~ normal(0.0, beta_sd);
  sigma_tot ~ normal(0.0, hypot(sigma_X_scale, sigma_y_scale));
  rho_proc ~ beta(2.0, 2.0);

  raw_cf ~ normal(cf_mean, cf_sd > 0.0 ? cf_sd : 0.1);
  z_cs ~ std_normal();
  z_ri ~ std_normal();
  z_linf ~ std_normal();
  z_k ~ std_normal();
  z_t0 ~ std_normal();
  z_sig_mat ~ std_normal();

  raw_theta_mat ~ beta(theta_mat_alpha, theta_mat_beta);
  raw_phi_day1 ~ beta(phi_day1_alpha, phi_day1_beta);
  raw_phi_day1_1 ~ beta(phi_day1_1_alpha, phi_day1_1_beta);
  raw_phi_juv ~ beta(phi_juv_alpha, phi_juv_beta);
  raw_phi_adult ~ beta(phi_adult_alpha, phi_adult_beta);
  raw_pf ~ beta(pf_alpha, pf_beta);
  raw_em_0 ~ beta(em_0_alpha, em_0_beta);
  raw_lift ~ beta(lift_alpha, lift_beta);

  for (t in 1:n_years) {
    for (m in 1:n_months) {
      for (k_idx in 1:n_sites) {
        if (y[t, m, k_idx] > -900.0) {
          y[t, m, k_idx] ~ normal(mu_log_nests[t, k_idx][m], sigma_tot[k_idx]);
        }
      }
    }
  }
}

generated quantities {
  vector[n_obs_total] log_lik;
  {
    int obs_idx = 0;
    for (t in 1:n_years) {
      for (m in 1:n_months) {
        for (k_idx in 1:n_sites) {
          if (y[t, m, k_idx] > -900.0) {
            obs_idx += 1;
            log_lik[obs_idx] = normal_lpdf(y[t, m, k_idx] | mu_log_nests[t, k_idx][m], sigma_tot[k_idx]);
          }
        }
      }
    }
  }

  vector[n_years] total_nesters_ts;
  vector[n_years] total_nests_ts;
  for (t in 1:n_years) {
    real sum_nesters = 0.0;
    real sum_nests = 0.0;
    for (k_idx in 1:n_sites) {
      sum_nesters += exp(eta[t] + a[k_idx]);
      real sd_cond = sqrt(rho_proc[k_idx] * (1.0 - rho_proc[k_idx])) * sigma_tot[k_idx];
      for (m in 1:n_months) {
        real x_draw;
        if (y[t, m, k_idx] > -900.0) {
          real mu_cond = (1.0 - rho_proc[k_idx]) * mu_log_nests[t, k_idx][m] + rho_proc[k_idx] * y[t, m, k_idx];
          x_draw = normal_rng(mu_cond, sd_cond);
        } else {
          x_draw = normal_rng(mu_log_nests[t, k_idx][m], sigma_X[k_idx]);
        }
        sum_nests += exp(x_draw);
      }
    }
    total_nesters_ts[t] = sum_nesters;
    total_nests_ts[t] = sum_nests;
  }
  real terminal_nesters = total_nesters_ts[n_years];

  vector[n_scl_grid] ane_scl_curve;
  for (g in 1:n_scl_grid) {
    real len_g = fmin(scl_grid[g], mat_p * linf);
    vector[pathway_horizon + 1] pw = calc_demographic_pathway_full(
      len_g, pathway_horizon, linf, k, t0, lmat, sig_mat, mat_p,
      phi_juv, phi_adult, pf, ri
    );
    ane_scl_curve[g] = sum(pw[1:pathway_horizon]);
  }

  vector[n_ref_sizes] ref_scls;
  matrix[n_ref_sizes, pathway_horizon] ane_ref_waves;
  vector[n_ref_sizes] ane_ref_totals;
  real min_cum_p_first = 1.0;
  for (idx in 1:n_ref_sizes) {
    real s_len = fmin(ref_size_fracs[idx] * linf, mat_p * linf);
    ref_scls[idx] = s_len;
    vector[pathway_horizon + 1] pw = calc_demographic_pathway_full(
      s_len, pathway_horizon, linf, k, t0, lmat, sig_mat, mat_p,
      phi_juv, phi_adult, pf, ri
    );
    ane_ref_waves[idx] = to_row_vector(pw[1:pathway_horizon]);
    ane_ref_totals[idx] = sum(pw[1:pathway_horizon]);
    if (pw[pathway_horizon + 1] < min_cum_p_first) {
      min_cum_p_first = pw[pathway_horizon + 1];
    }
  }

  real delta_emergence = fmax(0.0, em_1 - em_0);
  real delta_hatchlings = cs * delta_emergence;
  real delta_age1 = delta_hatchlings * phi_year1;
  vector[pathway_horizon + 1] nest_ane_wave;
  nest_ane_wave[1] = 0.0;
  for (h in 1:pathway_horizon) {
    nest_ane_wave[h + 1] = delta_age1 * ane_ref_waves[1, h];
  }
  real ane_nest = sum(nest_ane_wave);

  real ane_yearling = ane_ref_totals[1];
  real ane_subadult = ane_ref_totals[3];
  real ane_adult = ane_ref_totals[n_ref_sizes];

  vector[pathway_horizon] take_ane_wave = rep_vector(0.0, pathway_horizon);
  real take_ane_annual = 0.0;
  for (s in 1:n_ref_sizes) {
    real eff_take_s = stage_take_per_year[s] * stage_mort_prob[s];
    take_ane_annual += eff_take_s * ane_ref_totals[s];
    take_ane_wave += eff_take_s * to_vector(ane_ref_waves[s]);
  }

  real quota_adult = take_ane_annual / ane_adult;
  real quota_subadult = take_ane_annual / ane_subadult;
  real quota_yearling = take_ane_annual / ane_yearling;
  real quota_nest = ane_nest > 0 ? (take_ane_annual / ane_nest) : 0.0;
}
'

MARSS_HETEROGENEITY_STAN_SRC <- '
// =============================================================================
// stan/marss_beach_heterogeneity.stan
// Multi-Beach MARSS Trend Heterogeneity Model (Z = I_K)
// =============================================================================

data {
  int<lower=2> n_years;
  int<lower=1> n_months;
  int<lower=2> n_sites;
  array[n_years, n_months, n_sites] real y;
  int<lower=1> n_obs_total;
  int<lower=0, upper=1> fix_period;

  real eta0_mean;
  real<lower=0> eta0_sd;
  real<lower=0> period_mean;
  real<lower=0> period_sd;
  real<lower=0> beta_sd;
  real<lower=0> sigma_X_scale;
  real<lower=0> sigma_y_scale;
  real<lower=0> sigma_proc_scale;
  real<lower=1> cf_mean;
  real<lower=0> cf_sd;
}

parameters {
  vector<lower=-1.0, upper=1.0>[n_sites] r_site;
  vector[n_sites] eta0_site;
  vector<lower=1e-6, upper=1.0>[n_sites] sigma_proc;
  matrix<lower=-6.0, upper=6.0>[n_years - 1, n_sites] z_proc;

  vector[n_sites] beta_cos;
  vector[n_sites] beta_sin;
  vector<lower=4.0, upper=24.0>[n_sites] period_free;
  vector<lower=1e-6, upper=2.0>[n_sites] sigma_tot;
  vector<lower=0.01, upper=0.99>[n_sites] rho_proc;

  real<lower=1.0> raw_cf;
}

transformed parameters {
  real cf = (cf_sd > 0.0) ? raw_cf : cf_mean;
  vector[n_sites] period = (fix_period == 1) ? rep_vector(period_mean, n_sites) : period_free;
  vector[n_sites] sigma_X = sqrt(rho_proc) .* sigma_tot;

  matrix[n_years, n_sites] eta_site;
  for (k_idx in 1:n_sites) {
    eta_site[1, k_idx] = eta0_site[k_idx];
    for (t in 2:n_years) {
      eta_site[t, k_idx] = eta_site[t - 1, k_idx] + r_site[k_idx] + sigma_proc[k_idx] * z_proc[t - 1, k_idx];
    }
  }

  array[n_years, n_sites] vector[n_months] mu_log_nests;
  for (t in 1:n_years) {
    for (k_idx in 1:n_sites) {
      vector[n_months] s_tmk;
      for (m in 1:n_months) {
        real tau = (t - 1) * n_months + m;
        real angle = 2.0 * pi() * tau / period[k_idx];
        s_tmk[m] = beta_cos[k_idx] * cos(angle) + beta_sin[k_idx] * sin(angle);
      }
      mu_log_nests[t, k_idx] = eta_site[t, k_idx] + log(cf) + log_softmax(s_tmk) - 0.5 * square(sigma_X[k_idx]);
    }
  }
}

model {
  r_site ~ normal(0.0, 0.25);
  eta0_site ~ normal(eta0_mean, eta0_sd);
  sigma_proc ~ normal(0.0, sigma_proc_scale);
  to_vector(z_proc) ~ std_normal();

  period_free ~ normal(period_mean, period_sd);
  beta_cos ~ normal(0.0, beta_sd);
  beta_sin ~ normal(0.0, beta_sd);
  sigma_tot ~ normal(0.0, hypot(sigma_X_scale, sigma_y_scale));
  rho_proc ~ beta(2.0, 2.0);
  raw_cf ~ normal(cf_mean, cf_sd > 0.0 ? cf_sd : 0.1);

  for (t in 1:n_years) {
    for (m in 1:n_months) {
      for (k_idx in 1:n_sites) {
        if (y[t, m, k_idx] > -900.0) {
          y[t, m, k_idx] ~ normal(mu_log_nests[t, k_idx][m], sigma_tot[k_idx]);
        }
      }
    }
  }
}

generated quantities {
  vector[n_obs_total] log_lik;
  {
    int obs_idx = 0;
    for (t in 1:n_years) {
      for (m in 1:n_months) {
        for (k_idx in 1:n_sites) {
          if (y[t, m, k_idx] > -900.0) {
            obs_idx += 1;
            log_lik[obs_idx] = normal_lpdf(y[t, m, k_idx] | mu_log_nests[t, k_idx][m], sigma_tot[k_idx]);
          }
        }
      }
    }
  }

  real max_abs_trend_diff = 0.0;
  for (i in 1:(n_sites - 1)) {
    for (j in (i + 1):n_sites) {
      real d = abs(r_site[i] - r_site[j]);
      if (d > max_abs_trend_diff) max_abs_trend_diff = d;
    }
  }
}
'

get_unified_model <- function() {
  if (is.null(.stan_models_env$unified)) {
    repo_path <- "stan/ane_common_currency.stan"
    if (file.exists(repo_path)) {
      .stan_models_env$unified <- cmdstanr::cmdstan_model(repo_path, quiet = TRUE)
    } else {
      f_path <- file.path(tempdir(), "ane_common_currency.stan")
      writeLines(ANE_UNIFIED_STAN_SRC, f_path, useBytes = TRUE)
      .stan_models_env$unified <- cmdstanr::cmdstan_model(f_path, quiet = TRUE)
    }
  }
  .stan_models_env$unified
}

get_marss_model <- function() {
  if (is.null(.stan_models_env$marss)) {
    repo_path <- "stan/marss_beach_heterogeneity.stan"
    if (file.exists(repo_path)) {
      .stan_models_env$marss <- cmdstanr::cmdstan_model(repo_path, quiet = TRUE)
    } else {
      f_path <- file.path(tempdir(), "marss_beach_heterogeneity.stan")
      writeLines(MARSS_HETEROGENEITY_STAN_SRC, f_path, useBytes = TRUE)
      .stan_models_env$marss <- cmdstanr::cmdstan_model(f_path, quiet = TRUE)
    }
  }
  .stan_models_env$marss
}

# =====================================================================
# GENERAL UTILITIES & DATA HELPERS
# =====================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

positive_or_stop <- function(x, label = "Value") {
  val <- suppressWarnings(as.numeric(x))
  if (length(val) != 1L || !is.finite(val) || val <= 0) {
    stop(label, " must be one finite value greater than zero.")
  }
  val
}

probability_or_stop <- function(x, label = "Probability") {
  val <- suppressWarnings(as.numeric(x))
  if (length(val) != 1L || !is.finite(val) || val < 0 || val > 1) {
    stop(label, " must be one finite probability between 0 and 1.")
  }
  val
}

safe_logit <- function(p, eps = 1e-4) {
  p_clip <- pmin(pmax(p, eps), 1 - eps)
  log(p_clip / (1 - p_clip))
}

beta_mom <- function(mean_val, sd_val) {
  if (is.na(sd_val) || sd_val <= 0 || mean_val <= 0 || mean_val >= 1) {
    return(list(active = 0L, alpha = 1.0, beta = 1.0))
  }
  v <- sd_val^2
  max_v <- mean_val * (1.0 - mean_val)
  if (v >= max_v) {
    return(list(active = 0L, alpha = 1.0, beta = 1.0))
  }
  common <- (mean_val * (1.0 - mean_val) / v) - 1.0
  list(active = 1L, alpha = mean_val * common, beta = (1.0 - mean_val) * common)
}

compute_CMP_constant <- function(Lambda, Nu, Mu, Tol = 0.01, Max = 200, Log = TRUE, Type = "Z") {
  if ((!is.na(Lambda) && Lambda > 10^Nu) || (!is.na(Mu) && Mu^Nu > 10^Nu)) {
    if (Type == "Z") {
      ln_Const <- Nu * Lambda^(1 / Nu) - ((Nu - 1) / (2 * Nu)) * log(Lambda) -
        ((Nu - 1) / 2) * log(2 * pi) - 0.5 * log(Nu)
    } else {
      ln_Const <- Nu * Mu - ((Nu - 1) / 2) * log(Mu) -
        ((Nu - 1) / 2) * log(2 * pi) - 0.5 * log(Nu)
    }
  } else {
    Const <- rep(0, Max + 1)
    Index <- 1
    Const[Index] <- 1
    while (Index <= Max && (Const[Index] / Const[1]) > Tol) {
      if (Type == "Z") Const[Index + 1] <- Const[Index] * (Lambda / Index^Nu)
      if (Type == "S") Const[Index + 1] <- Const[Index] * (Mu / Index)^Nu
      Index <- Index + 1
    }
    ln_Const <- log(sum(Const))
  }
  if (Log) ln_Const else exp(ln_Const)
}

dCMP <- function(x, lambda, mu, nu, log = TRUE, tol = 0.01, iter.max = 200) {
  if (missing(mu) && !missing(lambda)) {
    loglike <- x * log(lambda) - nu * lfactorial(x) -
      compute_CMP_constant(Lambda = lambda, Nu = nu, Mu = NA, Tol = tol, Max = iter.max, Log = TRUE, Type = "Z")
  } else {
    loglike <- nu * x * log(mu) - nu * lfactorial(x) -
      compute_CMP_constant(Lambda = NA, Nu = nu, Mu = mu, Tol = tol, Max = iter.max, Log = TRUE, Type = "S")
  }
  if (log) loglike else exp(loglike)
}

rCMP <- function(n, lambda, mu, nu, tol = 0.01, x_max = 200) {
  x <- 0:x_max
  probs <- if (missing(mu) && !missing(lambda)) {
    dCMP(x, lambda = lambda, nu = nu, log = FALSE, tol = tol, iter.max = x_max)
  } else {
    dCMP(x, mu = mu, nu = nu, log = FALSE, tol = tol, iter.max = x_max)
  }
  probs[!is.finite(probs) | probs < 0] <- 0
  if (sum(probs) <= 0) probs[1] <- 1
  sample(x, size = n, replace = TRUE, prob = probs / sum(probs))
}

draw_bounded_probability <- function(mean_val, sd_val, label = "Probability") {
  if (!is.finite(sd_val) || sd_val <= 0) return(mean_val)
  truncnorm::rtruncnorm(1L, a = 0, b = 1, mean = mean_val, sd = sd_val)
}

draw_interaction_count <- function(expected_count, mode = "fixed", cmp_nu = 1,
                                   observer_coverage = 1.0, count_type = "total") {
  if (!is.finite(expected_count) || expected_count <= 0) return(0)
  total_exp <- if (identical(count_type, "observed")) expected_count / max(observer_coverage, 1e-4) else expected_count
  if (mode == "fixed") return(total_exp)
  if (mode == "poisson") return(stats::rpois(1L, lambda = total_exp))
  as.numeric(rCMP(1L, mu = total_exp, nu = cmp_nu, x_max = max(200L, as.integer(ceiling(total_exp * 5)))))
}

# =====================================================================
# BIOLOGICAL NESTING-SEASON INDEXING & DATA VALIDATION
# =====================================================================

biological_month_order <- function(season_start_month = 4L) {
  s <- as.integer(season_start_month)
  ((s - 1L + 0:11) %% 12L) + 1L
}

add_nesting_season <- function(df, season_start_month = 4L) {
  s <- as.integer(season_start_month)
  if (!"Month" %in% names(df) || all(is.na(df$Month))) {
    df$Season <- as.integer(df$Year)
    df$Seq_Month <- 1L
    return(df)
  }
  m <- as.integer(df$Month)
  y <- as.integer(df$Year)
  df$Season <- ifelse(m >= s, y, y - 1L)
  df$Seq_Month <- ((m - s) %% 12L) + 1L
  df
}

complete_nesting_seasons <- function(df, season_start_month = 4L) {
  indexed <- add_nesting_season(df, season_start_month = season_start_month)
  if (all(is.na(indexed$Month))) return(sort(unique(indexed$Season)))
  tab <- indexed %>%
    group_by(Season) %>%
    summarise(n_m = length(unique(Seq_Month)), .groups = "drop") %>%
    filter(n_m >= 6L)
  if (nrow(tab) > 0) sort(tab$Season) else sort(unique(indexed$Season))
}

normalise_monitoring_status <- function(df) {
  if (!"Count" %in% names(df)) stop("Data must contain a Count column.")
  df$Count <- suppressWarnings(as.numeric(df$Count))
  if (!"Monitored" %in% names(df)) {
    df$Monitored <- !is.na(df$Count)
    return(df)
  }
  raw_status <- trimws(tolower(as.character(df$Monitored)))
  parsed_status <- rep(NA, length(raw_status))
  parsed_status[raw_status %in% c("1", "true", "t", "yes", "y", "monitored")] <- TRUE
  parsed_status[raw_status %in% c("0", "false", "f", "no", "n", "unmonitored", "")] <- FALSE
  parsed_status[is.na(parsed_status)] <- !is.na(df$Count[is.na(parsed_status)])
  df$Monitored <- parsed_status
  df$Count[!df$Monitored] <- NA_real_
  df
}

parse_month_token <- function(x) {
  s <- tolower(trimws(as.character(x)))
  s <- sub("^(month_|mo_|m_)", "", s)
  s <- sub("^m(?=[0-9]{1,2}$)", "", s, perl = TRUE)
  num <- suppressWarnings(as.integer(s))
  out <- ifelse(!is.na(num) & num >= 1L & num <= 12L, num, NA_integer_)
  m_abbr <- tolower(month.abb)
  m_full <- tolower(month.name)
  idx_abbr <- match(s, m_abbr)
  idx_full <- match(s, m_full)
  out[is.na(out) & !is.na(idx_abbr)] <- idx_abbr[is.na(out) & !is.na(idx_abbr)]
  out[is.na(out) & !is.na(idx_full)] <- idx_full[is.na(out) & !is.na(idx_full)]
  out
}

read_uploaded_table <- function(path) {
  lines <- readLines(path, n = 5L, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) == 0L) stop("Uploaded file is empty.")
  hdr <- lines[1L]
  n_tab <- lengths(regmatches(hdr, gregexpr("\t", hdr)))
  n_comma <- lengths(regmatches(hdr, gregexpr(",", hdr)))
  n_semi <- lengths(regmatches(hdr, gregexpr(";", hdr)))
  sep <- if (n_tab >= n_comma && n_tab >= n_semi && n_tab > 0L) {
    "\t"
  } else if (n_semi > n_comma && n_semi > 0L) {
    ";"
  } else {
    ","
  }
  read.delim(
    path,
    sep = sep,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN", "NULL", ".")
  )
}

guess_monitoring_mapping <- function(df) {
  orig_names <- names(df)
  low_names <- tolower(trimws(orig_names))
  
  find_regex <- function(pattern) {
    hit <- which(grepl(pattern, low_names, perl = TRUE))
    if (length(hit) > 0L) orig_names[hit[1L]] else NULL
  }
  
  year_col <- find_regex("^(year|season|yr)($|_|\\b)") %||% find_regex("(year|season)")
  month_col <- find_regex("^(month|mo)($|_|\\b)") %||% find_regex("^m$")
  date_col <- find_regex("^(date|survey_date|obs_date|sampling_date)($|_|\\b)")
  site_col <- find_regex("^(site|beach|location|subpopulation|rookery|station|sector)($|_|\\b)")
  count_col <- find_regex("^(count|nests|nest_count|total|total_nests|n|value|obs)($|_|\\b)")
  mon_col <- find_regex("^(monitored|surveyed|sampled|obs_status)($|_|\\b)")
  effort_col <- find_regex("^(effort|patrol|patrols|patrol_nights|survey_km|surveys|hours|nights)($|_|\\b)")
  
  reserved <- unique(c(year_col, month_col, date_col, site_col, count_col, mon_col, effort_col))
  other_cols <- setdiff(orig_names, reserved)
  month_tokens <- vapply(other_cols, parse_month_token, integer(1))
  wide_month_cols <- other_cols[!is.na(month_tokens)]
  
  if (!is.null(count_col)) {
    layout <- "long"
  } else if (length(wide_month_cols) >= 2L) {
    layout <- "wide_month"
  } else {
    layout <- "wide_site"
  }
  
  # For wide_site, keep remaining columns that look numeric (or all remaining if none parse)
  wide_site_cols <- other_cols
  if (length(other_cols) > 0L) {
    is_num_like <- vapply(other_cols, function(cl) {
      v <- df[[cl]]
      if (is.numeric(v)) return(TRUE)
      non_na <- trimws(as.character(v[!is.na(v) & nzchar(trimws(as.character(v)))]))
      if (length(non_na) == 0L) return(TRUE)
      mean(!is.na(suppressWarnings(as.numeric(non_na)))) >= 0.5
    }, logical(1))
    if (any(is_num_like)) wide_site_cols <- other_cols[is_num_like]
  }
  
  list(
    layout = layout,
    year_col = year_col,
    month_col = month_col,
    date_col = date_col,
    site_col = site_col,
    count_col = count_col,
    mon_col = mon_col,
    effort_col = effort_col,
    wide_month_cols = wide_month_cols,
    wide_site_cols = wide_site_cols,
    needs_review = is.null(year_col) && is.null(date_col)
  )
}

parse_flexible_monitoring_csv <- function(df, zero_mode = "na", mapping = NULL, standardize_effort = FALSE) {
  if (is.null(df) || nrow(df) == 0) stop("Uploaded file is empty.")
  orig_names <- names(df)
  
  auto <- guess_monitoring_mapping(df)
  layout <- if (!is.null(mapping$layout) && nzchar(mapping$layout)) mapping$layout else auto$layout
  year_col <- if (!is.null(mapping$year_col)) mapping$year_col else auto$year_col
  month_col <- if (!is.null(mapping$month_col)) mapping$month_col else auto$month_col
  date_col <- if (!is.null(mapping$date_col)) mapping$date_col else auto$date_col
  site_col <- if (!is.null(mapping$site_col)) mapping$site_col else auto$site_col
  count_col <- if (!is.null(mapping$count_col)) mapping$count_col else auto$count_col
  mon_col <- if (!is.null(mapping$mon_col)) mapping$mon_col else auto$mon_col
  effort_col <- if (!is.null(mapping$effort_col)) mapping$effort_col else auto$effort_col
  wide_month_cols <- if (!is.null(mapping$wide_month_cols)) mapping$wide_month_cols else auto$wide_month_cols
  wide_site_cols <- if (!is.null(mapping$wide_site_cols)) mapping$wide_site_cols else auto$wide_site_cols
  
  clean_opt <- function(x) if (is.null(x) || identical(x, "") || identical(x, ".none")) NULL else x
  year_col <- clean_opt(year_col)
  month_col <- clean_opt(month_col)
  date_col <- clean_opt(date_col)
  site_col <- clean_opt(site_col)
  count_col <- clean_opt(count_col)
  mon_col <- clean_opt(mon_col)
  effort_col <- clean_opt(effort_col)
  
  # If no Year column, try parsing Date column
  if (is.null(year_col) && !is.null(date_col) && date_col %in% orig_names) {
    raw_d <- trimws(as.character(df[[date_col]]))
    raw_d_ym <- ifelse(grepl("^[0-9]{4}[-/][0-9]{1,2}$", raw_d), paste0(raw_d, "-01"), raw_d)
    parsed_d <- suppressWarnings(as.Date(raw_d_ym))
    if (all(is.na(parsed_d))) {
      parsed_d <- suppressWarnings(as.Date(raw_d, format = "%m/%d/%Y"))
    }
    if (all(is.na(parsed_d))) {
      stop("Could not parse the selected Date column. Use YYYY-MM-DD or YYYY-MM, or assign a Year column.")
    }
    df$.parsed_year <- as.integer(format(parsed_d, "%Y"))
    df$.parsed_month <- as.integer(format(parsed_d, "%m"))
    year_col <- ".parsed_year"
    if (is.null(month_col)) month_col <- ".parsed_month"
  }
  
  if (is.null(year_col) || !(year_col %in% names(df))) {
    stop("Please assign a Year (or Date) column in the Column Mapping panel.")
  }
  
  fmt_label <- "Long"
  if (identical(layout, "long")) {
    if (is.null(count_col) || !(count_col %in% names(df))) {
      stop("Please assign a Count column for Long format, or switch Layout to Wide-by-Site / Wide-by-Month.")
    }
    out <- data.frame(
      Year = suppressWarnings(as.integer(df[[year_col]])),
      Month = if (!is.null(month_col) && month_col %in% names(df)) parse_month_token(df[[month_col]]) else NA_integer_,
      Site = if (!is.null(site_col) && site_col %in% names(df)) as.character(df[[site_col]]) else "Site_1",
      Count = suppressWarnings(as.numeric(df[[count_col]])),
      stringsAsFactors = FALSE
    )
    if (!is.null(mon_col) && mon_col %in% names(df)) out$Monitored <- df[[mon_col]]
    if (!is.null(effort_col) && effort_col %in% names(df)) out$Effort <- suppressWarnings(as.numeric(df[[effort_col]]))
    fmt_label <- if (is.null(site_col)) "Long (single site)" else "Long"
  } else if (identical(layout, "wide_month")) {
    wide_month_cols <- intersect(wide_month_cols, names(df))
    if (length(wide_month_cols) == 0L) {
      stop("Please select at least one Month column for Wide-by-Month format.")
    }
    long_df <- tidyr::pivot_longer(
      df,
      cols = tidyselect::all_of(wide_month_cols),
      names_to = ".raw_month",
      values_to = "Count"
    )
    out <- data.frame(
      Year = suppressWarnings(as.integer(long_df[[year_col]])),
      Month = parse_month_token(long_df$.raw_month),
      Site = if (!is.null(site_col) && site_col %in% names(long_df)) as.character(long_df[[site_col]]) else "Site_1",
      Count = suppressWarnings(as.numeric(long_df$Count)),
      stringsAsFactors = FALSE
    )
    fmt_label <- "Wide-by-Month"
  } else {
    wide_site_cols <- intersect(wide_site_cols, names(df))
    wide_site_cols <- setdiff(wide_site_cols, c(year_col, month_col, date_col, ".parsed_year", ".parsed_month"))
    if (length(wide_site_cols) == 0L) {
      stop("Please select at least one Site/Beach count column in the Column Mapping panel.")
    }
    long_df <- tidyr::pivot_longer(
      df,
      cols = tidyselect::all_of(wide_site_cols),
      names_to = "Site",
      values_to = "Count"
    )
    out <- data.frame(
      Year = suppressWarnings(as.integer(long_df[[year_col]])),
      Month = if (!is.null(month_col) && month_col %in% names(long_df)) parse_month_token(long_df[[month_col]]) else NA_integer_,
      Site = as.character(long_df$Site),
      Count = suppressWarnings(as.numeric(long_df$Count)),
      stringsAsFactors = FALSE
    )
    fmt_label <- "Wide-by-Site"
  }
  
  out <- out[!is.na(out$Year), , drop = FALSE]
  out$Site <- trimws(as.character(out$Site))
  out$Site[is.na(out$Site) | out$Site == ""] <- "Site_1"
  out <- normalise_monitoring_status(out)
  
  n_zeros <- sum(out$Monitored & !is.na(out$Count) & out$Count == 0, na.rm = TRUE)
  if (n_zeros > 0L) {
    if (identical(zero_mode, "na")) {
      out$Count[out$Monitored & !is.na(out$Count) & out$Count == 0] <- NA_real_
      out$Monitored[is.na(out$Count)] <- FALSE
    } else if (identical(zero_mode, "floor")) {
      out$Count[out$Monitored & !is.na(out$Count) & out$Count == 0] <- 0.5
    }
  }
  
  effort_shift_pct <- NA_real_
  effort_standardized <- FALSE
  if ("Effort" %in% names(out)) {
    ok_eff <- is.finite(out$Effort) & out$Effort > 0 & is.finite(out$Year)
    if (sum(ok_eff) >= 6L) {
      yr_mid <- median(out$Year[ok_eff], na.rm = TRUE)
      e1 <- median(out$Effort[ok_eff & out$Year <= yr_mid], na.rm = TRUE)
      e2 <- median(out$Effort[ok_eff & out$Year > yr_mid], na.rm = TRUE)
      if (is.finite(e1) && e1 > 0 && is.finite(e2)) {
        effort_shift_pct <- 100 * (e2 - e1) / e1
      }
      if (isTRUE(standardize_effort)) {
        med_e <- median(out$Effort[ok_eff], na.rm = TRUE)
        idx_sc <- out$Monitored & is.finite(out$Count) & is.finite(out$Effort) & out$Effort > 0
        out$Count[idx_sc] <- out$Count[idx_sc] * (med_e / out$Effort[idx_sc])
        effort_standardized <- TRUE
      }
    }
  }
  
  attr(out, "detected_format") <- fmt_label
  attr(out, "n_zeros_handled") <- n_zeros
  attr(out, "zero_mode") <- zero_mode
  attr(out, "effort_shift_pct") <- effort_shift_pct
  attr(out, "effort_standardized") <- effort_standardized
  out
}

# =====================================================================
# UNIFIED STAN ARRAY BUILDER & ESTIMATION ENGINE
# =====================================================================

longest_continuous_run <- function(obs_logical) {
  if (!any(obs_logical)) return(0L)
  r <- rle(as.logical(obs_logical))
  if (!any(r$values)) return(0L)
  as.integer(max(r$lengths[r$values]))
}

reference_site_diagnostics <- function(site, analysis_year, observed) {
  df_chk <- data.frame(
    Site = as.character(site),
    Year = as.integer(analysis_year),
    Obs = as.logical(observed),
    stringsAsFactors = FALSE
  )
  all_yrs <- sort(unique(df_chk$Year))
  first_yr <- min(all_yrs)
  sites <- sort(unique(df_chk$Site))
  
  diag_rows <- lapply(sites, function(st) {
    sub <- df_chk[df_chk$Site == st, , drop = FALSE]
    obs_by_yr <- vapply(all_yrs, function(y) any(sub$Obs[sub$Year == y]), logical(1))
    data.frame(
      Site = st,
      Eligible_First_Year = obs_by_yr[1],
      Completeness = mean(obs_by_yr),
      Longest_Continuous_Run = longest_continuous_run(obs_by_yr),
      stringsAsFactors = FALSE
    )
  })
  diag_df <- bind_rows(diag_rows)
  elig <- diag_df %>%
    filter(Eligible_First_Year) %>%
    arrange(desc(Completeness), desc(Longest_Continuous_Run), Site)
  if (nrow(elig) == 0L) {
    # Fallback: pick most complete site even if first year missing
    elig <- diag_df %>% arrange(desc(Completeness), desc(Longest_Continuous_Run), Site)
  }
  list(
    first_year = first_yr,
    eligible_sites = elig$Site,
    diagnostics = diag_df
  )
}

recommend_reference_site_from_observations <- function(df, season_start_month = 4L) {
  indexed <- add_nesting_season(df, season_start_month = season_start_month)
  monitored <- if ("Monitored" %in% names(indexed)) indexed$Monitored else !is.na(indexed$Count)
  observed <- monitored & !is.na(indexed$Count) & is.finite(indexed$Count) & indexed$Count > 0
  diag <- reference_site_diagnostics(indexed$Site, indexed$Season, observed)
  best <- diag$eligible_sites[1]
  row_b <- diag$diagnostics[diag$diagnostics$Site == best, , drop = FALSE]
  reason <- sprintf(
    "Highest completeness (%.1f%% of years observed; longest continuous run %d yr).",
    100 * row_b$Completeness, row_b$Longest_Continuous_Run
  )
  list(
    reference_site = best,
    first_year = diag$first_year,
    selection_reason = reason,
    diagnostics = diag$diagnostics
  )
}

build_monitoring_array <- function(df, season_start_month = 4L, reference_site = NULL) {
  df <- normalise_monitoring_status(df)
  has_monthly <- any(!is.na(df$Month))
  indexed <- add_nesting_season(df, season_start_month = season_start_month)
  
  all_years <- seq(min(indexed$Season, na.rm = TRUE), max(indexed$Season, na.rm = TRUE))
  sites <- sort(unique(as.character(indexed$Site)))
  if (!is.null(reference_site) && reference_site %in% sites) {
    sites <- c(reference_site, setdiff(sites, reference_site))
  }
  
  n_years <- length(all_years)
  n_months <- if (has_monthly) 12L else 1L
  n_sites <- length(sites)
  y_arr <- array(-999.0, dim = c(n_years, n_months, n_sites))
  
  for (k_idx in seq_len(n_sites)) {
    st <- sites[k_idx]
    sub <- indexed[indexed$Site == st & indexed$Monitored & !is.na(indexed$Count) & indexed$Count > 0, , drop = FALSE]
    if (nrow(sub) == 0L) next
    for (r_i in seq_len(nrow(sub))) {
      t_idx <- match(sub$Season[r_i], all_years)
      m_idx <- if (has_monthly) as.integer(sub$Seq_Month[r_i]) else 1L
      if (!is.na(t_idx) && !is.na(m_idx) && m_idx >= 1L && m_idx <= n_months) {
        y_arr[t_idx, m_idx, k_idx] <- log(sub$Count[r_i])
      }
    }
  }
  
  # Also build observed annual summary table for plotting
  obs_annual <- indexed %>%
    group_by(Season, Site) %>%
    summarise(
      Obs_Nests = if (all(is.na(Count) | !Monitored)) NA_real_ else sum(Count[Monitored], na.rm = TRUE),
      n_months_obs = sum(Monitored & !is.na(Count) & Count > 0),
      .groups = "drop"
    ) %>%
    rename(Year = Season)
  
  list(
    y_arr = y_arr,
    years = all_years,
    sites = sites,
    has_monthly = has_monthly,
    obs_annual = obs_annual
  )
}

build_app_stan_data <- function(y_arr, params, cf_sd = 0.0, fix_period = 1L,
                                use_param_uncertainty = 0L) {
  dims <- dim(y_arr)
  n_years <- dims[1]
  n_months <- dims[2]
  n_sites <- dims[3]
  n_obs_total <- sum(y_arr > -900.0)
  
  # Estimate sensible eta0_mean from first observed year
  y1 <- y_arr[1, , 1]
  y1_obs <- y1[y1 > -900.0]
  first_nests <- if (length(y1_obs) > 0) sum(exp(y1_obs)) else {
    all_obs <- y_arr[y_arr > -900.0]
    if (length(all_obs) > 0) median(exp(all_obs)) * n_months else 100.0
  }
  eta0_mean <- log(max(1.0, first_nests / params$cf))
  
  scl_min <- round(0.20 * params$linf, 1)
  scl_grid <- seq(scl_min, params$mat_p * params$linf, length.out = 60L)
  ref_fracs <- c(0.25, 0.50, 0.75, params$lmat / params$linf, params$mat_p)
  theta_mat <- min(0.985, max(0.05, params$lmat / params$linf))
  
  list(
    n_years = n_years,
    n_months = n_months,
    n_sites = n_sites,
    y = y_arr,
    n_obs_total = as.integer(n_obs_total),
    fix_period = as.integer(fix_period),
    eta0_mean = eta0_mean,
    eta0_sd = 2.5,
    period_mean = 12.0,
    period_sd = 0.5,
    beta_sd = 1.0,
    sigma_X_scale = 0.25,
    sigma_y_scale = 0.50,
    sigma_proc_scale = 0.25,
    site_a_sd = 2.0,
    use_param_uncertainty = as.integer(use_param_uncertainty),
    cf_mean = max(1.0, params$cf), cf_sd = cf_sd,
    cs_mean = 100.0, cs_sd = 0.0,
    ri_mean = max(1.0, params$ri), ri_sd = 0.0,
    linf_mean = params$linf, linf_sd = 0.0,
    k_mean = params$k, k_sd = 0.0,
    t0_mean = params$t0, t0_sd = 0.0,
    theta_mat_mean = theta_mat, theta_mat_active = 0L, theta_mat_alpha = 1.0, theta_mat_beta = 1.0,
    sig_mat_mean = params$sig_mat, sig_mat_sd = 0.0,
    mat_p = params$mat_p,
    phi_day1_mean = 0.5, phi_day1_active = 0L, phi_day1_alpha = 1.0, phi_day1_beta = 1.0,
    phi_day1_1_mean = 0.5, phi_day1_1_active = 0L, phi_day1_1_alpha = 1.0, phi_day1_1_beta = 1.0,
    phi_juv_mean = params$pj, phi_juv_active = 0L, phi_juv_alpha = 1.0, phi_juv_beta = 1.0,
    phi_adult_mean = params$pa, phi_adult_active = 0L, phi_adult_alpha = 1.0, phi_adult_beta = 1.0,
    pf_mean = params$pf, pf_active = 0L, pf_alpha = 1.0, pf_beta = 1.0,
    em_0_mean = 0.60, em_0_active = 0L, em_0_alpha = 1.0, em_0_beta = 1.0,
    lift_mean = 0.25, lift_active = 0L, lift_alpha = 1.0, lift_beta = 1.0,
    pathway_horizon = 50L,
    proj_horizon = 30L,
    n_scl_grid = length(scl_grid),
    scl_grid = scl_grid,
    n_ref_sizes = length(ref_fracs),
    ref_size_fracs = ref_fracs,
    adult_take_per_year = 20.0,
    stage_take_per_year = c(0.0, 0.0, 0.0, 0.0, 20.0),
    stage_mort_prob = rep(1.0, 5L),
    benchmark_n0 = 500.0,
    take_density_dependent = 1L,
    carrying_capacity = 0.0,
    quasi_ext_threshold = 20.0
  )
}

make_unified_init <- function(sdata, period_init = NULL, jitter = 0.05) {
  n_years <- sdata$n_years
  n_sites <- sdata$n_sites
  if (is.null(period_init)) period_init <- rep(sdata$period_mean, n_sites)
  init_list <- list(
    eta0 = sdata$eta0_mean + rnorm(1, 0, jitter),
    r = rnorm(1, 0, jitter * 0.2),
    sigma_proc = 0.05 * exp(rnorm(1, 0, jitter)),
    z_proc = rnorm(n_years - 1L, 0, jitter),
    beta_cos = rnorm(n_sites, 0, jitter),
    beta_sin = rnorm(n_sites, 0, jitter),
    period_free = period_init,
    sigma_tot = rep(0.25 * exp(rnorm(1, 0, jitter)), n_sites),
    rho_proc = rep(0.50, n_sites),
    raw_cf = max(1.05, sdata$cf_mean + rnorm(1, 0, jitter)),
    z_cs = 0.0, z_ri = 0.0, z_linf = 0.0, z_k = 0.0, z_t0 = 0.0, z_sig_mat = 0.0,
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

make_marss_init <- function(mdata, period_init = NULL, jitter = 0.05) {
  n_years <- mdata$n_years
  n_sites <- mdata$n_sites
  if (is.null(period_init)) period_init <- rep(mdata$period_mean, n_sites)
  list(
    r_site = rnorm(n_sites, 0, jitter * 0.2),
    eta0_site = rep(mdata$eta0_mean, n_sites) + rnorm(n_sites, 0, jitter),
    sigma_proc = rep(0.05, n_sites),
    z_proc = matrix(rnorm((n_years - 1L) * n_sites, 0, jitter), nrow = n_years - 1L, ncol = n_sites),
    beta_cos = rnorm(n_sites, 0, jitter),
    beta_sin = rnorm(n_sites, 0, jitter),
    period_free = period_init,
    sigma_tot = rep(0.25, n_sites),
    rho_proc = rep(0.50, n_sites),
    raw_cf = max(1.05, mdata$cf_mean)
  )
}

compute_geweke_z_vec <- function(x, frac1 = 0.1, frac2 = 0.5) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 20L) return(NA_real_)
  n1 <- max(5L, floor(frac1 * n))
  n2 <- max(5L, floor(frac2 * n))
  if (n1 + n2 > n) return(NA_real_)
  x1 <- x[seq_len(n1)]
  x2 <- x[seq(n - n2 + 1L, n)]
  spec0 <- function(v) {
    m <- length(v)
    if (m < 4L) return(var(v) / max(1L, m))
    v_c <- v - mean(v)
    ac <- tryCatch(acf(v_c, lag.max = min(m - 1L, max(2L, floor(sqrt(m)))), plot = FALSE)$acf[-1], error = function(e) numeric(0))
    s2 <- var(v_c)
    if (!is.finite(s2) || s2 <= 0) return(0)
    k_max <- length(ac)
    if (k_max > 0L) {
      w <- 1 - seq_len(k_max) / (k_max + 1)
      s2 <- s2 * max(0.05, 1 + 2 * sum(w * ac, na.rm = TRUE))
    }
    s2 / m
  }
  se <- sqrt(spec0(x1) + spec0(x2))
  if (!is.finite(se) || se <= 0) return(0.0)
  (mean(x1) - mean(x2)) / se
}

run_unified_stan_fit <- function(df, params, reference_site = NULL,
                                 season_start_month = 4L,
                                 six_month_sites = character(0),
                                 sampling_mode = "fast",
                                 cf_sd = 0.0,
                                 seed = 20261026L) {
  arr <- build_monitoring_array(df, season_start_month = season_start_month, reference_site = reference_site)
  n_sites <- length(arr$sites)
  fix_period <- if (length(six_month_sites) > 0 && arr$has_monthly) 0L else 1L
  period_init <- ifelse(arr$sites %in% six_month_sites, 6.0, 12.0)
  
  sdata <- build_app_stan_data(
    arr$y_arr, params = params, cf_sd = cf_sd,
    fix_period = fix_period, use_param_uncertainty = if (is.finite(cf_sd) && cf_sd > 0) 1L else 0L
  )
  
  mcmc_cfg <- if (identical(sampling_mode, "reference")) {
    list(chains = 4L, warmup = 1000L, sampling = 2000L, adapt_delta = 0.95, max_treedepth = 10L)
  } else {
    list(chains = 2L, warmup = 300L, sampling = 500L, adapt_delta = 0.95, max_treedepth = 10L)
  }
  
  mod_unified <- get_unified_model()
  fit <- mod_unified$sample(
    data = sdata,
    seed = seed,
    output_dir = tempdir(),
    save_warmup = FALSE,
    init = function() make_unified_init(sdata, period_init = period_init, jitter = 0.05),
    chains = mcmc_cfg$chains,
    parallel_chains = min(mcmc_cfg$chains, parallel::detectCores(logical = TRUE)),
    iter_warmup = mcmc_cfg$warmup,
    iter_sampling = mcmc_cfg$sampling,
    adapt_delta = mcmc_cfg$adapt_delta,
    max_treedepth = mcmc_cfg$max_treedepth,
    refresh = 0,
    show_messages = FALSE
  )
  
  r_draws <- as.numeric(fit$draws("r", format = "draws_matrix"))
  sigma_proc_draws <- as.numeric(fit$draws("sigma_proc", format = "draws_matrix"))
  eta_mat <- as.matrix(fit$draws("eta", format = "draws_matrix"))
  a_mat <- if (n_sites > 1L) {
    cbind(0.0, as.matrix(fit$draws("a_free", format = "draws_matrix")))
  } else {
    matrix(0.0, nrow = length(r_draws), ncol = 1L)
  }
  sigma_y_mat <- as.matrix(fit$draws("sigma_y", format = "draws_matrix"))
  
  # Regional annual nesters matrix (draws x years)
  n_draws <- nrow(eta_mat)
  n_yrs <- ncol(eta_mat)
  regional_nesters <- matrix(0.0, nrow = n_draws, ncol = n_yrs)
  for (k_idx in seq_len(n_sites)) {
    regional_nesters <- regional_nesters + exp(sweep(eta_mat, 1L, a_mat[, k_idx], "+"))
  }
  
  diag_vars <- c("r", "sigma_proc", "sigma_y", "terminal_nesters", "eta")
  if (n_sites > 1L) diag_vars <- c(diag_vars, "a_free")
  diag_sum <- as.data.frame(fit$summary(variables = diag_vars))
  draw_arr <- tryCatch(fit$draws(variables = diag_vars, format = "draws_matrix"), error = function(e) NULL)
  if (!is.null(draw_arr)) {
    gz <- vapply(diag_sum$variable, function(vn) {
      if (vn %in% colnames(draw_arr)) compute_geweke_z_vec(draw_arr[, vn]) else NA_real_
    }, numeric(1))
    diag_sum$geweke_z <- round(gz, 3)
  } else {
    diag_sum$geweke_z <- NA_real_
  }
  hmc_diag <- tryCatch({
    ds <- fit$diagnostic_summary(quiet = TRUE)
    list(
      num_divergent = sum(ds$num_divergent %||% 0L, na.rm = TRUE),
      num_max_treedepth = sum(ds$num_max_treedepth %||% 0L, na.rm = TRUE)
    )
  }, error = function(e) list(num_divergent = NA_integer_, num_max_treedepth = NA_integer_))
  
  list(
    cmdstan_fit = fit,
    sdata = sdata,
    y_arr = arr$y_arr,
    years = arr$years,
    sites = arr$sites,
    reference_site = arr$sites[1],
    has_monthly = arr$has_monthly,
    obs_annual = arr$obs_annual,
    period_init = period_init,
    fix_period = fix_period,
    mcmc_cfg = mcmc_cfg,
    sampling_mode = sampling_mode,
    draws = list(
      U = r_draws,
      Q = sigma_proc_draws^2,
      sigma_proc = sigma_proc_draws,
      R = sigma_y_mat^2,
      X = eta_mat,
      A = if (n_sites > 1L) a_mat else NULL,
      regional_nesters = regional_nesters
    ),
    summary = diag_sum,
    hmc_diag = hmc_diag
  )
}

run_bayesian_marss_check <- function(fit_obj, params, trend_diff_tol = 0.02, prob_threshold = 0.90, seed = 20261526L) {
  y_arr <- fit_obj$y_arr
  n_sites <- dim(y_arr)[3]
  if (n_sites < 2L) {
    return(list(
      status = "BYPASSED_SINGLE_SITE",
      n_sites = n_sites,
      delta_elpd_loo = NA_real_,
      se_delta_elpd = NA_real_,
      prob_max_trend_diff_gt_tol = NA_real_,
      max_trend_diff_median = NA_real_,
      trend_heterogeneity_flag = FALSE,
      process_asynchrony_flag = FALSE,
      recommendation = "Single monitoring site (K = 1); unified pooled model applies directly.",
      fit_sep = NULL
    ))
  }
  
  marss_data <- list(
    n_years = dim(y_arr)[1],
    n_months = dim(y_arr)[2],
    n_sites = n_sites,
    y = y_arr,
    n_obs_total = as.integer(sum(y_arr > -900.0)),
    fix_period = fit_obj$fix_period,
    eta0_mean = fit_obj$sdata$eta0_mean,
    eta0_sd = 2.5,
    period_mean = 12.0,
    period_sd = 0.5,
    beta_sd = 1.0,
    sigma_X_scale = 0.25,
    sigma_y_scale = 0.50,
    sigma_proc_scale = 0.25,
    cf_mean = max(1.0, params$cf),
    cf_sd = 0.0
  )
  
  mod_marss <- get_marss_model()
  cfg <- fit_obj$mcmc_cfg
  fit_sep <- mod_marss$sample(
    data = marss_data,
    seed = seed,
    output_dir = tempdir(),
    save_warmup = FALSE,
    init = function() make_marss_init(marss_data, period_init = fit_obj$period_init, jitter = 0.05),
    chains = cfg$chains,
    parallel_chains = min(cfg$chains, parallel::detectCores(logical = TRUE)),
    iter_warmup = cfg$warmup,
    iter_sampling = cfg$sampling,
    adapt_delta = cfg$adapt_delta,
    max_treedepth = cfg$max_treedepth,
    refresh = 0,
    show_messages = FALSE
  )
  
  loo_pooled <- loo::loo(fit_obj$cmdstan_fit$draws("log_lik"))
  loo_sep <- loo::loo(fit_sep$draws("log_lik"))
  comp <- loo::loo_compare(list(pooled = loo_pooled, separate = loo_sep))
  delta_elpd <- loo_sep$estimates["elpd_loo", "Estimate"] - loo_pooled$estimates["elpd_loo", "Estimate"]
  se_diff <- comp[2, "se_diff"]
  
  max_diff_draws <- as.numeric(fit_sep$draws("max_abs_trend_diff", format = "draws_matrix"))
  prob_div <- mean(max_diff_draws > trend_diff_tol)
  
  trend_flag <- isTRUE(prob_div > prob_threshold)
  async_flag <- isTRUE(!trend_flag && (delta_elpd > 2.0 * se_diff))
  
  rec <- if (trend_flag) {
    "TREND_HETEROGENEITY_FLAGGED: Beaches exhibit divergent long-term trends (r_k); consider modeling beaches separately."
  } else if (async_flag) {
    "PROCESS_ASYNCHRONY_NOTE: Beaches share a compatible long-term trend (r) but exhibit out-of-phase annual fluctuations."
  } else {
    "OK: Beach trajectories are compatible with a shared regional metapopulation model."
  }
  
  r_site_mat <- as.matrix(fit_sep$draws("r_site", format = "draws_matrix"))
  eta_site_draws <- fit_sep$draws("eta_site", format = "draws_matrix")
  
  list(
    status = "EVALUATED",
    n_sites = n_sites,
    delta_elpd_loo = delta_elpd,
    se_delta_elpd = se_diff,
    prob_max_trend_diff_gt_tol = prob_div,
    max_trend_diff_median = median(max_diff_draws),
    trend_heterogeneity_flag = trend_flag,
    process_asynchrony_flag = async_flag,
    recommendation = rec,
    r_site_medians = apply(r_site_mat, 2, median),
    fit_sep = fit_sep,
    eta_site_draws = eta_site_draws
  )
}

# =====================================================================
# ANE DEMOGRAPHIC KERNELS (ALIGNED WITH STAN & MANUSCRIPT EQS. 11–26)
# =====================================================================

siders_forced_maturity_age <- function(linf, k, t0, max_age_prop = 0.99) {
  t0 - log(1 - max_age_prop) / k
}

siders_vbgf_age_from_length <- function(length_cm, linf, k, t0) {
  if (!is.finite(length_cm) || length_cm <= 0) return(t0)
  if (length_cm >= 0.99 * linf) return(siders_forced_maturity_age(linf, k, t0, 0.99))
  t0 - log(1 - length_cm / linf) / k
}

current_model_params <- function(input) {
  list(
    ri = positive_or_stop(input$remig_int, "Remigration interval"),
    cf = positive_or_stop(input$clutch_freq, "Clutch frequency"),
    pf = probability_or_stop(input$pf, "Proportion female"),
    linf = positive_or_stop(input$linf, "Linf"),
    k = positive_or_stop(input$k, "Growth coefficient k"),
    t0 = as.numeric(input$tknot),
    lmat = positive_or_stop(input$lmat, "Length at maturity"),
    sig_mat = positive_or_stop(input$sig_mat, "Maturity-ogive width"),
    mat_p = 0.99,
    max_age = siders_forced_maturity_age(input$linf, input$k, input$tknot),
    pj = probability_or_stop(input$ane_pj, "Juvenile survival"),
    pa = probability_or_stop(input$ane_pa, "Adult survival")
  )
}

first_nesting_path <- function(length_cm, params, horizon) {
  mat_p <- params$mat_p %||% 0.99
  if (length_cm >= mat_p * params$linf) {
    return(list(
      survival_to_year = c(params$pa, rep(0, max(0, horizon - 1L))),
      first_nesting_probability = c(1.0, rep(0, max(0, horizon - 1L)))
    ))
  }
  age0 <- siders_vbgf_age_from_length(length_cm, params$linf, params$k, params$t0)
  ages <- age0 + seq(0, horizon - 1L)
  lengths <- pmin(pmax(0, params$linf * (1 - exp(-params$k * (ages - params$t0)))), mat_p * params$linf)
  p_trans <- ifelse(lengths >= mat_p * params$linf, 1, plogis((lengths - params$lmat) / params$sig_mat))
  prod_not <- c(1, cumprod(1 - p_trans[-length(p_trans)]))
  p_first <- p_trans * prod_not
  annual_phi <- (1 - p_trans) * params$pj + p_trans * params$pa
  cum_surv <- cumprod(annual_phi)
  list(survival_to_year = cum_surv, first_nesting_probability = p_first)
}

fishery_ane_kernel <- function(length_cm, mortality, params, horizon) {
  path <- first_nesting_path(length_cm, params, horizon)
  path$survival_to_year * path$first_nesting_probability * mortality * params$pf / params$ri
}

conservation_ane_schedule <- function(type = c("nests", "yearlings", "adults"),
                                      amount, params, eggs = 100, hatch = 0.65,
                                      emergence = 0.85, year1 = 0.025,
                                      release_age = 1,
                                      emergence_basis = c("conditional_on_hatching", "per_egg"),
                                      counterfactual_emergence_per_egg = 0) {
  type <- match.arg(type)
  emergence_basis <- match.arg(emergence_basis)
  horizon <- length(amount)
  gain <- rep(0, horizon)
  
  if (type == "nests") {
    prot_per_egg <- if (emergence_basis == "conditional_on_hatching") hatch * emergence else emergence
    delta_em <- max(0, prot_per_egg - counterfactual_emergence_per_egg)
    cohort_age1 <- amount * eggs * delta_em * year1
    len1 <- max(1e-3, params$linf * (1 - exp(-params$k * (1 - params$t0))))
    kern <- fishery_ane_kernel(len1, 1.0, params, horizon)
    for (t in seq_len(horizon)) {
      if (cohort_age1[t] > 0 && t < horizon) {
        rem <- horizon - t
        gain[(t + 1):horizon] <- gain[(t + 1):horizon] + cohort_age1[t] * kern[seq_len(rem)]
      }
    }
  } else if (type == "yearlings") {
    len_rel <- max(1e-3, params$linf * (1 - exp(-params$k * (release_age - params$t0))))
    kern <- fishery_ane_kernel(len_rel, 1.0, params, horizon)
    for (t in seq_len(horizon)) {
      if (amount[t] > 0) {
        rem <- horizon - t + 1L
        gain[t:horizon] <- gain[t:horizon] + amount[t] * kern[seq_len(rem)]
      }
    }
  } else {
    kern <- fishery_ane_kernel(params$mat_p * params$linf, 1.0, params, horizon)
    for (t in seq_len(horizon)) {
      if (amount[t] > 0) {
        rem <- horizon - t + 1L
        gain[t:horizon] <- gain[t:horizon] + amount[t] * kern[seq_len(rem)]
      }
    }
  }
  gain
}

siders_fishery_ane_simulations <- function(interactions, length_cm, mortality, params, n_sims,
                                           interaction_count_mode = "fixed", cmp_nu = 1,
                                           observer_coverage = 1.0, count_type = "total",
                                           log_length_sd = 0, logit_mortality_sd = 0,
                                           length_mortality_rho = 0,
                                           ri_sd = 0, pj_sd = 0, pa_sd = 0, pf_sd = 0,
                                           force_all_interactions_fatal = FALSE) {
  horizon <- length(interactions)
  if (length(length_cm) == 1L) length_cm <- rep(length_cm, horizon)
  if (length(mortality) == 1L) mortality <- rep(mortality, horizon)
  if (force_all_interactions_fatal) mortality[] <- 1.0
  
  res <- matrix(0, nrow = n_sims, ncol = horizon)
  for (sim_i in seq_len(n_sims)) {
    p_sim <- params
    p_sim$pj <- draw_bounded_probability(params$pj, pj_sd)
    p_sim$pa <- draw_bounded_probability(params$pa, pa_sd)
    p_sim$pf <- draw_bounded_probability(params$pf, pf_sd)
    if (ri_sd > 0) p_sim$ri <- truncnorm::rtruncnorm(1L, a = 1, b = Inf, mean = params$ri, sd = ri_sd)
    
    for (t in seq_len(horizon)) {
      cnt <- draw_interaction_count(interactions[t], interaction_count_mode, cmp_nu, observer_coverage, count_type)
      if (cnt <= 0 || mortality[t] <= 0) next
      len_t <- if (log_length_sd > 0) exp(rnorm(1L, log(length_cm[t]), log_length_sd)) else length_cm[t]
      mort_t <- if (logit_mortality_sd > 0 && !(mortality[t] %in% c(0, 1))) {
        plogis(rnorm(1L, safe_logit(mortality[t]), logit_mortality_sd))
      } else mortality[t]
      rem <- horizon - t + 1L
      kern <- fishery_ane_kernel(len_t, mort_t, p_sim, rem)
      res[sim_i, t:horizon] <- res[sim_i, t:horizon] + cnt * kern
    }
  }
  res
}

# Extension 1 (Balanced DD N_t / N_0) + Extension 3 (Carrying Capacity K)
project_population_step <- function(abundance, start_abundance, loss, gain, U, Q, standard_normal,
                                    take_density_dependent = TRUE, carrying_capacity = 0) {
  scale_dd <- if (isTRUE(take_density_dependent)) {
    abundance / pmax(start_abundance, 1e-6)
  } else {
    rep(1.0, length(abundance))
  }
  post_take <- pmax(0.0, abundance - scale_dd * loss)
  r_eff <- if (is.finite(carrying_capacity) && carrying_capacity > 0) {
    ifelse(U > 0, U * pmax(0.0, 1.0 - abundance / carrying_capacity), U)
  } else {
    U
  }
  next_n <- pmax(0.0, post_take * exp(r_eff + sqrt(pmax(0.0, Q)) * standard_normal) + scale_dd * gain)
  if (is.finite(carrying_capacity) && carrying_capacity > 0) {
    next_n <- pmin(carrying_capacity, next_n)
  }
  next_n
}

# =====================================================================
# EXAMPLE DATASETS & SCHEDULE HELPERS
# =====================================================================

ux_example_csv <- function(kind, years = 2026:2075) {
  if (kind == "monthly") {
    txt <- "Year,Month,Site,Count,Monitored\n2006,4,example_beach_a,50,TRUE\n2006,4,example_beach_b,31,TRUE\n2006,5,example_beach_a,81,TRUE\n2006,5,example_beach_b,49,TRUE\n2006,6,example_beach_a,135,TRUE\n2006,6,example_beach_b,77,TRUE\n2006,7,example_beach_a,190,TRUE\n2006,7,example_beach_b,105,TRUE\n2006,8,example_beach_a,197,TRUE\n2006,8,example_beach_b,110,TRUE\n2006,9,example_beach_a,156,TRUE\n2006,9,example_beach_b,91,TRUE\n2006,10,example_beach_a,107,TRUE\n2006,10,example_beach_b,66,TRUE\n2006,11,example_beach_a,68,TRUE\n2006,11,example_beach_b,43,TRUE\n2006,12,example_beach_a,44,TRUE\n2006,12,example_beach_b,28,TRUE\n2007,1,example_beach_a,29,TRUE\n2007,1,example_beach_b,17,TRUE\n2007,2,example_beach_a,24,TRUE\n2007,2,example_beach_b,13,TRUE\n2007,3,example_beach_a,34,TRUE\n2007,3,example_beach_b,19,TRUE\n2007,4,example_beach_a,52,TRUE\n2007,4,example_beach_b,30,TRUE\n2007,5,example_beach_a,79,TRUE\n2007,5,example_beach_b,44,TRUE\n2007,6,example_beach_a,123,TRUE\n2007,6,example_beach_b,69,TRUE\n2007,7,example_beach_a,169,TRUE\n2007,7,example_beach_b,,FALSE\n2007,8,example_beach_a,182,TRUE\n2007,8,example_beach_b,112,TRUE\n2007,9,example_beach_a,156,TRUE\n2007,9,example_beach_b,99,TRUE\n2007,10,example_beach_a,115,TRUE\n2007,10,example_beach_b,72,TRUE\n2007,11,example_beach_a,75,TRUE\n2007,11,example_beach_b,44,TRUE\n2007,12,example_beach_a,46,TRUE\n2007,12,example_beach_b,26,TRUE\n2008,1,example_beach_a,28,TRUE\n2008,1,example_beach_b,15,TRUE\n2008,2,example_beach_a,21,TRUE\n2008,2,example_beach_b,12,TRUE\n2008,3,example_beach_a,,FALSE\n2008,3,example_beach_b,18,TRUE\n2008,4,example_beach_a,47,TRUE\n2008,4,example_beach_b,26,TRUE\n2008,5,example_beach_a,70,TRUE\n2008,5,example_beach_b,41,TRUE\n2008,6,example_beach_a,114,TRUE\n2008,6,example_beach_b,71,TRUE\n2008,7,example_beach_a,170,TRUE\n2008,7,example_beach_b,108,TRUE\n2008,8,example_beach_a,196,TRUE\n2008,8,example_beach_b,121,TRUE\n2008,9,example_beach_a,,FALSE\n2008,9,example_beach_b,100,TRUE\n2008,10,example_beach_a,119,TRUE\n2008,10,example_beach_b,67,TRUE\n2008,11,example_beach_a,71,TRUE\n2008,11,example_beach_b,39,TRUE\n2008,12,example_beach_a,42,TRUE\n2008,12,example_beach_b,23,TRUE\n2009,1,example_beach_a,25,TRUE\n2009,1,example_beach_b,15,TRUE\n2009,2,example_beach_a,20,TRUE\n2009,2,example_beach_b,12,TRUE\n2009,3,example_beach_a,31,TRUE\n2009,3,example_beach_b,20,TRUE\n2009,4,example_beach_a,44,TRUE\n2009,4,example_beach_b,28,TRUE\n2009,5,example_beach_a,72,TRUE\n2009,5,example_beach_b,45,TRUE\n2009,6,example_beach_a,124,TRUE\n2009,6,example_beach_b,76,TRUE\n2009,7,example_beach_a,185,TRUE\n2009,7,example_beach_b,108,TRUE\n2009,8,example_beach_a,201,TRUE\n2009,8,example_beach_b,113,TRUE\n2009,9,example_beach_a,161,TRUE\n2009,9,example_beach_b,89,TRUE\n2009,10,example_beach_a,107,TRUE\n2009,10,example_beach_b,61,TRUE\n2009,11,example_beach_a,64,TRUE\n2009,11,example_beach_b,38,TRUE\n2009,12,example_beach_a,39,TRUE\n2009,12,example_beach_b,,FALSE\n2010,1,example_beach_a,26,TRUE\n2010,1,example_beach_b,16,TRUE\n2010,2,example_beach_a,22,TRUE\n2010,2,example_beach_b,13,TRUE\n2010,3,example_beach_a,34,TRUE\n2010,3,example_beach_b,20,TRUE\n2010,4,example_beach_a,48,TRUE\n2010,4,example_beach_b,29,TRUE\n2010,5,example_beach_a,77,TRUE\n2010,5,example_beach_b,45,TRUE\n2010,6,example_beach_a,126,TRUE\n2010,6,example_beach_b,,FALSE\n2010,7,example_beach_a,174,TRUE\n2010,7,example_beach_b,96,TRUE\n2010,8,example_beach_a,179,TRUE\n2010,8,example_beach_b,102,TRUE\n2010,9,example_beach_a,145,TRUE\n2010,9,example_beach_b,87,TRUE\n2010,10,example_beach_a,102,TRUE\n2010,10,example_beach_b,64,TRUE\n2010,11,example_beach_a,67,TRUE\n2010,11,example_beach_b,42,TRUE\n2010,12,example_beach_a,43,TRUE\n2010,12,example_beach_b,26,TRUE\n2011,1,example_beach_a,28,TRUE\n2011,1,example_beach_b,16,TRUE\n2011,2,example_beach_a,,FALSE\n2011,2,example_beach_b,12,TRUE\n2011,3,example_beach_a,31,TRUE\n2011,3,example_beach_b,17,TRUE\n2011,4,example_beach_a,48,TRUE\n2011,4,example_beach_b,27,TRUE\n2011,5,example_beach_a,72,TRUE\n2011,5,example_beach_b,40,TRUE\n2011,6,example_beach_a,112,TRUE\n2011,6,example_beach_b,64,TRUE\n2011,7,example_beach_a,157,TRUE\n2011,7,example_beach_b,95,TRUE\n2011,8,example_beach_a,,FALSE\n2011,8,example_beach_b,109,TRUE\n2011,9,example_beach_a,152,TRUE\n2011,9,example_beach_b,95,TRUE\n2011,10,example_beach_a,112,TRUE\n2011,10,example_beach_b,68,TRUE\n2011,11,example_beach_a,71,TRUE\n2011,11,example_beach_b,41,TRUE\n2011,12,example_beach_a,43,TRUE\n2011,12,example_beach_b,24,TRUE\n2012,1,example_beach_a,26,TRUE\n2012,1,example_beach_b,14,TRUE\n2012,2,example_beach_a,19,TRUE\n2012,2,example_beach_b,11,TRUE\n2012,3,example_beach_a,28,TRUE\n2012,3,example_beach_b,17,TRUE\n2012,4,example_beach_a,43,TRUE\n2012,4,example_beach_b,25,TRUE\n2012,5,example_beach_a,65,TRUE\n2012,5,example_beach_b,40,TRUE\n2012,6,example_beach_a,110,TRUE\n2012,6,example_beach_b,69,TRUE\n2012,7,example_beach_a,166,TRUE\n2012,7,example_beach_b,104,TRUE\n2012,8,example_beach_a,190,TRUE\n2012,8,example_beach_b,114,TRUE\n2012,9,example_beach_a,161,TRUE\n2012,9,example_beach_b,92,TRUE\n2012,10,example_beach_a,110,TRUE\n2012,10,example_beach_b,61,TRUE\n2012,11,example_beach_a,65,TRUE\n2012,11,example_beach_b,,FALSE\n2012,12,example_beach_a,38,TRUE\n2012,12,example_beach_b,22,TRUE\n2013,1,example_beach_a,23,TRUE\n2013,1,example_beach_b,14,TRUE\n2013,2,example_beach_a,19,TRUE\n2013,2,example_beach_b,12,TRUE\n2013,3,example_beach_a,30,TRUE\n2013,3,example_beach_b,19,TRUE\n2013,4,example_beach_a,43,TRUE\n2013,4,example_beach_b,27,TRUE\n2013,5,example_beach_a,70,TRUE\n2013,5,example_beach_b,,FALSE\n2013,6,example_beach_a,120,TRUE\n2013,6,example_beach_b,72,TRUE\n2013,7,example_beach_a,175,TRUE\n2013,7,example_beach_b,99,TRUE\n2013,8,example_beach_a,185,TRUE\n2013,8,example_beach_b,102,TRUE\n2013,9,example_beach_a,146,TRUE\n2013,9,example_beach_b,82,TRUE\n2013,10,example_beach_a,98,TRUE\n2013,10,example_beach_b,57,TRUE\n2013,11,example_beach_a,60,TRUE\n2013,11,example_beach_b,37,TRUE\n2013,12,example_beach_a,38,TRUE\n2013,12,example_beach_b,24,TRUE"
    return(read.csv(text = txt, stringsAsFactors = FALSE))
  } else if (kind == "annual") {
    txt <- "Year,Month,Site,Count,Monitored\n2006,,example_beach_a,1115,TRUE\n2006,,example_beach_b,649,TRUE\n2007,,example_beach_a,1077,TRUE\n2007,,example_beach_b,640,TRUE\n2008,,example_beach_a,1075,TRUE\n2008,,example_beach_b,643,TRUE\n2009,,example_beach_a,1079,TRUE\n2009,,example_beach_b,632,TRUE\n2010,,example_beach_a,1042,TRUE\n2010,,example_beach_b,606,TRUE\n2011,,example_beach_a,1014,TRUE\n2011,,example_beach_b,605,TRUE\n2012,,example_beach_a,1020,TRUE\n2012,,example_beach_b,608,TRUE\n2013,,example_beach_a,1013,TRUE\n2013,,example_beach_b,590,TRUE\n2014,,example_beach_a,974,TRUE\n2014,,example_beach_b,573,TRUE\n2015,,example_beach_a,958,TRUE\n2015,,example_beach_b,577,TRUE\n2016,,example_beach_a,969,TRUE\n2016,,example_beach_b,574,TRUE\n2017,,example_beach_a,946,TRUE\n2017,,example_beach_b,550,TRUE\n2018,,example_beach_a,912,TRUE\n2018,,example_beach_b,539,TRUE\n2019,,example_beach_a,910,TRUE\n2019,,example_beach_b,547,TRUE\n2020,,example_beach_a,912,TRUE\n2020,,example_beach_b,536,TRUE\n2021,,example_beach_a,883,TRUE\n2021,,example_beach_b,515,TRUE\n2022,,example_beach_a,860,TRUE\n2022,,example_beach_b,512,TRUE\n2023,,example_beach_a,864,TRUE\n2023,,example_beach_b,516,TRUE\n2024,,example_beach_a,859,TRUE\n2024,,example_beach_b,502,TRUE\n2025,,example_beach_a,825,TRUE\n2025,,example_beach_b,484,TRUE"
    return(read.csv(text = txt, stringsAsFactors = FALSE))
  } else if (kind == "threat") {
    return(data.frame(
      year = years,
      turtles = ifelse(seq_along(years) <= 5, 120, ifelse(seq_along(years) <= 10, 80, 40)),
      median_cm = ifelse(seq_along(years) <= 5, 90, ifelse(seq_along(years) <= 10, 100, 110)),
      mortality = ifelse(seq_along(years) <= 5, 0.35, ifelse(seq_along(years) <= 10, 0.25, 0.15)),
      stringsAsFactors = FALSE
    ))
  } else {
    amt <- switch(kind,
                  nests = ifelse(seq_along(years) <= 5, 100, ifelse(seq_along(years) <= 10, 200, 300)),
                  yearlings = ifelse(seq_along(years) <= 5, 20, ifelse(seq_along(years) <= 10, 30, 40)),
                  adults = ifelse(seq_along(years) <= 5, 2, ifelse(seq_along(years) <= 10, 4, 6))
    )
    return(data.frame(Year = years, Amount = amt, stringsAsFactors = FALSE))
  }
}

build_walkthrough_bundle <- function() {
  set.seed(20261127)
  yrs <- 2006:2025
  n_y <- length(yrs)
  # True latent trajectory declining at ~ -5.2%/yr (r = -0.053)
  r_true <- -0.053
  eta_true <- log(480) + r_true * (seq_len(n_y) - 1) + cumsum(c(0, rnorm(n_y - 1, 0, 0.08)))
  cf_val <- 5.5
  a2 <- -0.45
  cnt_a <- round(cf_val * exp(eta_true + rnorm(n_y, 0, 0.14)))
  cnt_b <- round(cf_val * exp(eta_true + a2 + rnorm(n_y, 0, 0.17)))
  mon_a <- rep(TRUE, n_y); mon_b <- rep(TRUE, n_y)
  # Realistic survey gaps
  mon_a[c(4, 11)] <- FALSE; cnt_a[c(4, 11)] <- NA_real_
  mon_b[c(7, 15, 16)] <- FALSE; cnt_b[c(7, 15, 16)] <- NA_real_
  
  df_raw <- rbind(
    data.frame(Year = yrs, Month = NA_integer_, Site = "Beach_North", Count = cnt_a, Monitored = mon_a, stringsAsFactors = FALSE),
    data.frame(Year = yrs, Month = NA_integer_, Site = "Beach_South", Count = cnt_b, Monitored = mon_b, stringsAsFactors = FALSE)
  )
  df_raw <- df_raw[order(df_raw$Year, df_raw$Site), ]
  rownames(df_raw) <- NULL
  attr(df_raw, "detected_format") <- "Guided Tour (20-yr declining example)"
  attr(df_raw, "n_zeros_handled") <- 0L
  
  # Precomputed posterior draws (250 draws) matching run_unified_stan_fit() schema
  n_d <- 250L
  r_draws <- rnorm(n_d, mean = -0.053, sd = 0.014)
  sp_draws <- rlnorm(n_d, meanlog = log(0.11), sdlog = 0.18)
  sy_a <- rlnorm(n_d, meanlog = log(0.16), sdlog = 0.15)
  sy_b <- rlnorm(n_d, meanlog = log(0.20), sdlog = 0.15)
  a_free <- rnorm(n_d, mean = a2, sd = 0.06)
  a_mat <- cbind(0.0, a_free)
  
  eta_mat <- matrix(0.0, nrow = n_d, ncol = n_y)
  for (i in seq_len(n_d)) {
    eta_mat[i, ] <- eta_true[1] + r_draws[i] * (seq_len(n_y) - 1) + rnorm(n_y, 0, 0.05)
  }
  reg_n <- exp(eta_mat) + exp(sweep(eta_mat, 1L, a_free, "+"))
  term_n <- reg_n[, n_y]
  
  y_arr <- array(-999.0, dim = c(n_y, 1L, 2L))
  for (t in seq_len(n_y)) {
    if (mon_a[t] && is.finite(cnt_a[t])) y_arr[t, 1L, 1L] <- log(cnt_a[t])
    if (mon_b[t] && is.finite(cnt_b[t])) y_arr[t, 1L, 2L] <- log(cnt_b[t])
  }
  
  sum_row <- function(vname, vec) {
    data.frame(
      variable = vname,
      mean = mean(vec),
      median = median(vec),
      sd = sd(vec),
      mad = mad(vec),
      q5 = as.numeric(quantile(vec, 0.05)),
      q95 = as.numeric(quantile(vec, 0.95)),
      rhat = round(runif(1, 1.000, 1.008), 4),
      ess_bulk = round(runif(1, 420, 780), 1),
      ess_tail = round(runif(1, 390, 720), 1),
      geweke_z = round(runif(1, -1.1, 1.1), 3),
      stringsAsFactors = FALSE
    )
  }
  diag_sum <- rbind(
    sum_row("r", r_draws),
    sum_row("sigma_proc", sp_draws),
    sum_row("sigma_y[1]", sy_a),
    sum_row("sigma_y[2]", sy_b),
    sum_row("terminal_nesters", term_n),
    sum_row("a_free[1]", a_free)
  )
  
  fit_obj <- list(
    cmdstan_fit = NULL,
    sdata = list(eta0_mean = log(480)),
    y_arr = y_arr,
    years = yrs,
    sites = c("Beach_North", "Beach_South"),
    reference_site = "Beach_North",
    has_monthly = FALSE,
    obs_annual = NULL,
    period_init = c(12.0, 12.0),
    fix_period = 1L,
    mcmc_cfg = list(chains = 2L, warmup = 300L, sampling = 500L),
    sampling_mode = "walkthrough",
    draws = list(
      U = r_draws,
      Q = sp_draws^2,
      sigma_proc = sp_draws,
      R = cbind(sy_a^2, sy_b^2),
      X = eta_mat,
      A = a_mat,
      regional_nesters = reg_n
    ),
    summary = diag_sum,
    hmc_diag = list(num_divergent = 0L, num_max_treedepth = 0L)
  )
  
  marss_obj <- list(
    status = "EVALUATED",
    n_sites = 2L,
    delta_elpd_loo = -1.4,
    se_delta_elpd = 2.1,
    prob_max_trend_diff_gt_tol = 0.14,
    max_trend_diff_median = 0.008,
    trend_heterogeneity_flag = FALSE,
    process_asynchrony_flag = FALSE,
    r_site_medians = c(-0.052, -0.055),
    recommendation = "OK: Beach trajectories are compatible with a shared regional metapopulation model.",
    fit_sep = NULL
  )
  
  list(df = df_raw, fit = fit_obj, marss = marss_obj, preset = "wp_leatherback")
}

align_annual_schedule <- function(yr_vec, val_vec, target_years) {
  out <- rep(0, length(target_years))
  idx <- match(as.integer(target_years), as.integer(yr_vec))
  ok <- !is.na(idx)
  out[ok] <- as.numeric(val_vec[idx[ok]])
  out[!is.finite(out)] <- 0
  out
}

validate_threat_schedule <- function(df, target_years) {
  req_cols <- c("year", "turtles", "median_cm", "mortality")
  names(df) <- tolower(names(df))
  if (!all(req_cols %in% names(df))) {
    stop("Threat CSV must contain columns: year, turtles, median_cm, mortality.")
  }
  idx <- match(as.integer(target_years), as.integer(df$year))
  data.frame(
    year = target_years,
    turtles = ifelse(is.na(idx), 0, pmax(0, as.numeric(df$turtles[idx]))),
    median_cm = ifelse(is.na(idx), NA_real_, as.numeric(df$median_cm[idx])),
    mortality = ifelse(is.na(idx), 0, pmin(1, pmax(0, as.numeric(df$mortality[idx])))),
    stringsAsFactors = FALSE
  )
}

# =====================================================================
# UI HELPERS
# =====================================================================

ux_info <- function(label, text) {
  bslib::popover(
    tags$button(type = "button", class = "btn btn-link ux-info", `aria-label` = label, shiny::icon("circle-info")),
    text, placement = "bottom"
  )
}

ux_number <- function(inputId, label, value = NA_real_, min = 0, max = NA, step = 0.01, tip = NULL) {
  lbl <- if (!is.null(tip) && nzchar(tip)) tagList(label, ux_info(label, tip)) else label
  numericInput(inputId, lbl, value = value, min = min, max = max, step = step)
}

ux_section <- function(title, subtitle, ...) {
  div(class = "ux-section", h2(title), p(class = "ux-lead", subtitle), ...)
}

ux_back_next <- function(back_id, back_label, next_id, next_label) {
  div(
    class = "ux-footer",
    if (!is.null(back_id)) actionButton(back_id, back_label, class = "btn-link") else span(),
    if (!is.null(next_id)) actionButton(next_id, next_label, class = "btn-primary") else span()
  )
}

tech_only <- function(...) {
  conditionalPanel("input.tech_details === true", ...)
}

plain_only <- function(...) {
  conditionalPanel("input.tech_details !== true", ...)
}

ux_threat_ui <- function() {
  tagList(
    conditionalPanel(
      "input.threat_input_type == 'static' || !input.threat_input_type",
      fluidRow(
        column(4, numericInput("threat_interactions", "Annual turtle interactions:", 10, min = 0, step = 1)),
        column(4, numericInput("threat_mean_len", tagList("Median carapace length (cm):", ux_info("Carapace length", "Approximate shell length of affected turtles. If unsure, use ~40% of max size for juveniles, ~75% for subadults, or ~95% for adults.")), 141.3, min = 1, step = 1)),
        column(4, numericInput("threat_mort_score", "Interaction mortality (0–1):", 1.0, min = 0, max = 1, step = 0.05))
      )
    ),
    tags$details(
      style = "margin-bottom: 8px;",
      tags$summary("Optional: need interactions to change over time? (step-change or CSV)"),
      div(
        style = "padding-top: 8px;",
        radioButtons(
          "threat_input_type", NULL,
          c("Same each year" = "static", "Step-change builder" = "builder", "Upload annual CSV" = "table"),
          selected = "static", inline = TRUE
        ),
        conditionalPanel(
          "input.threat_input_type == 'builder'",
          fluidRow(
            column(6, numericInput("builder_start_year", "Start year", 2026, step = 1)),
            column(6, numericInput("builder_end_year", "End year", 2075, step = 1))
          ),
          fluidRow(
            column(6, numericInput("builder_reduction_year", "Year reduction took effect", 2031, step = 1)),
            column(6, numericInput("builder_baseline_take", "Pre-reduction annual take", 120, min = 0)),
            column(6, numericInput("builder_reduced_take", "Post-reduction annual take", 40, min = 0)),
            column(6, numericInput("builder_mean_cm", "Median carapace length (cm)", 100, min = 1)),
            column(6, numericInput("builder_mortality", "Mortality rate (0–1)", 0.35, min = 0, max = 1, step = 0.05))
          ),
          actionButton("apply_builder_schedule", "Generate & Apply Schedule", class = "btn-sm btn-primary mb-2")
        ),
        conditionalPanel(
          "input.threat_input_type == 'table'",
          downloadButton("download_threat_template", "Download example threat CSV", class = "btn-outline-primary btn-sm mb-2"),
          fileInput("threat_csv", "Upload threat schedule (.csv)", accept = ".csv"),
          helpText("Required columns: year, turtles, median_cm, mortality.")
        )
      )
    )
  )
}

ux_action_ui <- function() {
  tagList(
    selectInput(
      "action_type", "Which conservation action?",
      choices = c("Choose an action..." = "", "A: Protect Nests", "B: Headstarting", "C: Stop Adult Poaching"),
      selected = ""
    ),
    conditionalPanel(
      "input.action_type && input.action_type.length > 0",
      uiOutput("ux_action_amount_help"),
      conditionalPanel(
        "input.action_input_type == 'static' || !input.action_input_type",
        conditionalPanel("input.action_type == 'A: Protect Nests'", numericInput("action_static_nests", "Nests protected per year:", 100, min = 0, step = 1)),
        conditionalPanel("input.action_type == 'B: Headstarting'", numericInput("action_static_head", "Net-additional yearlings released per year:", 50, min = 0, step = 1)),
        conditionalPanel("input.action_type == 'C: Stop Adult Poaching'", numericInput("action_static_adults", "Adult deaths averted per year:", 10, min = 0, step = 1))
      ),
      tags$details(
        style = "margin-bottom: 8px;",
        tags$summary("Optional: upload a year-by-year schedule (.csv)"),
        div(
          style = "padding-top: 8px;",
          radioButtons("action_input_type", NULL, c("Same each year" = "static", "Upload annual CSV" = "table"), selected = "static", inline = TRUE),
          conditionalPanel(
            "input.action_input_type == 'table'",
            fileInput("action_csv", "Upload action schedule (.csv)", accept = ".csv"),
            helpText("Required columns: Year, Amount.")
          )
        )
      ),
      conditionalPanel(
        "input.action_type == 'A: Protect Nests' || input.action_type == 'B: Headstarting'",
        tags$details(
          tags$summary("Optional: customize nest productivity & early survival"),
          div(style = "padding-top: 8px;",
              conditionalPanel(
                "input.action_type == 'A: Protect Nests'",
                numericInput("override_eggs", "Eggs per nest (CS)", 77.9, min = 1, step = 0.5),
                selectInput("action_emergence_basis", "Protected emergence basis", c("Emerged / hatched eggs" = "conditional_on_hatching", "Emerged / eggs laid" = "per_egg")),
                conditionalPanel("input.action_emergence_basis == 'conditional_on_hatching'", numericInput("action_protected_hatch", "With protection: hatching success (0–1)", 1.0, min = 0, max = 1, step = 0.01)),
                numericInput("action_protected_emergence", "With protection: emergence success (0–1)", 0.70, min = 0, max = 1, step = 0.01),
                numericInput("action_counterfactual_emergence", "Without protection: emergence per egg (0–1)", 0.60, min = 0, max = 1, step = 0.01),
                numericInput("override_syr1", "First-year survival (phi_yr1, 0–1)", 0.0625, min = 0, max = 1, step = 0.005)
              ),
              conditionalPanel(
                "input.action_type == 'B: Headstarting'",
                numericInput("action_release_age", "Release age (years):", 1, min = 0, step = 0.25)
              )
          )
        )
      )
    )
  )
}

ux_portfolio_ui <- function() {
  tagList(
    checkboxGroupInput(
      "portfolio_active", "Which pieces do you want to combine?",
      choices = c("Threat: Bycatch / Mortality", "A: Protect Nests", "B: Headstart Yearlings", "C: Stop Adult Poaching"),
      selected = character(0)
    ),
    conditionalPanel(
      "input.portfolio_active && input.portfolio_active.indexOf('A: Protect Nests') !== -1",
      div(style = "border-left: 4px solid #e69f00; padding: 10px 14px; margin: 10px 0; background: #fffaf2;",
          h6(tags$b("A. Protect Nests")),
          numericInput("portfolio_nests", "Nests protected per year:", 100, min = 0, step = 1),
          tags$details(
            tags$summary("Optional: nest productivity & first-year survival"),
            div(style = "padding-top: 6px;",
                numericInput("portfolio_eggs", "Eggs per nest:", 77.9, min = 1, step = 0.5),
                selectInput("portfolio_emergence_basis", "Emergence basis:", c("Emerged / hatched" = "conditional_on_hatching", "Emerged / egg" = "per_egg")),
                conditionalPanel("input.portfolio_emergence_basis == 'conditional_on_hatching'", numericInput("portfolio_protected_hatch", "Protected hatching success:", 1.0, min = 0, max = 1, step = 0.01)),
                numericInput("portfolio_protected_emergence", "Protected emergence success:", 0.70, min = 0, max = 1, step = 0.01),
                numericInput("portfolio_counterfactual_emergence", "Unprotected emergence per egg:", 0.60, min = 0, max = 1, step = 0.01),
                numericInput("portfolio_year1", "First-year survival (phi_yr1):", 0.0625, min = 0, max = 1, step = 0.005)
            )
          )
      )
    ),
    conditionalPanel(
      "input.portfolio_active && input.portfolio_active.indexOf('B: Headstart Yearlings') !== -1",
      div(style = "border-left: 4px solid #56b4e9; padding: 10px 14px; margin: 10px 0; background: #f5fbfe;",
          h6(tags$b("B. Headstart Yearlings")),
          numericInput("portfolio_head", "Net additional yearlings/yr:", 50, min = 0, step = 1),
          numericInput("portfolio_release_age", "Release age (years):", 1, min = 0, step = 0.25)
      )
    ),
    conditionalPanel(
      "input.portfolio_active && input.portfolio_active.indexOf('C: Stop Adult Poaching') !== -1",
      div(style = "border-left: 4px solid #009e73; padding: 10px 14px; margin: 10px 0; background: #f4fbf8;",
          h6(tags$b("C. Stop Adult Poaching")),
          numericInput("portfolio_adults", "Adult deaths averted/yr:", 10, min = 0, step = 1)
      )
    ),
    conditionalPanel(
      "input.portfolio_active && input.portfolio_active.indexOf('Threat: Bycatch / Mortality') !== -1",
      div(style = "border-left: 4px solid #d9534f; padding: 10px 14px; margin: 10px 0; background: #fff7f7;",
          h6(tags$b("Threat: Bycatch / Mortality")),
          numericInput("portfolio_threat_interactions", "Annual turtle interactions:", 10, min = 0, step = 1),
          numericInput("portfolio_threat_mean_len", "Median carapace length (cm):", 141.3, min = 1, step = 1),
          numericInput("portfolio_threat_mortality", "Mortality probability (D, 0–1):", 1.0, min = 0, max = 1, step = 0.05)
      )
    )
  )
}

ux_uncertainty_ui <- function() {
  tags$details(
    tags$summary(tags$b("Input uncertainty (optional)")),
    div(style = "padding-top: 8px;",
        selectInput("siders_count_mode", "Annual interaction-count distribution:", c("Fixed" = "fixed", "Poisson" = "poisson", "Conway-Maxwell-Poisson" = "cmp"), selected = "fixed"),
        conditionalPanel("input.siders_count_mode == 'cmp'", numericInput("siders_cmp_nu", "CMP dispersion (nu):", 1, min = 0.01, step = 0.05)),
        checkboxInput("siders_force_all_fatal", "Treat every interaction as fatal (D = 1)", FALSE),
        numericInput("siders_log_length_sd", "SD of log carapace length:", 0, min = 0, step = 0.01),
        numericInput("siders_logit_mortality_sd", "SD of logit mortality:", 0, min = 0, step = 0.01),
        numericInput("siders_ri_sd", "SD of remigration interval:", 0, min = 0, step = 0.01),
        numericInput("siders_pj_sd", "SD of juvenile survival:", 0, min = 0, max = 1, step = 0.001),
        numericInput("siders_pa_sd", "SD of adult survival:", 0, min = 0, max = 1, step = 0.001),
        numericInput("siders_pf_sd", "SD of proportion female:", 0, min = 0, max = 1, step = 0.001)
    )
  )
}

ux_methods_ui <- function() {
  tags$details(
    tags$summary("Methods and calculations"),
    p("Threat losses and conservation gains use the Unified Bayesian Common-Currency Framework (Conservation Biology, Eqs. 1–26). Mortality and female proportion are applied once; conservation gains represent net improvement over the unprotected counterfactual."),
    p("Projection removes Take prior to annual growth, propagates paired posterior draws of (r, sigma_proc) with optional carrying-capacity (K) damping, and adds matured Give. When proportional scaling is enabled, both Take and Give scale with N_t / N_0.")
  )
}

# =====================================================================
# UI LAYOUT
# =====================================================================

ui <- page_fluid(
  theme = bs_theme(version = 5, primary = "#185e55", bg = "#f8f7f2", fg = "#243d3a", base_font = "Arial"),
  tags$head(tags$style(HTML("
    body{background:#f8f7f2;color:#243d3a;font-family:Arial,Helvetica,sans-serif;}
    .ux-shell{max-width:1120px;margin:0 auto;padding:0 28px 35px;}
    .ux-brand{display:flex;justify-content:space-between;align-items:center;gap:20px;padding:24px 0;border-bottom:1px solid #d9dfd8;}
    .ux-brand h1{font-size:18px;font-weight:500;margin:0;line-height:1.3;}
    .ux-brand p{font-size:11px;letter-spacing:.1em;color:#596a66;margin:3px 0 0;}
    .ux-version{font-size:11px;color:#596a66;margin-top:5px;text-align:right;}
    .ux-nav{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:16px;margin:16px 0 24px;}
    .ux-nav button{border:0;border-bottom:2px solid #d9dfd8;background:transparent;text-align:left;padding:9px 0 12px;color:#596a66;font-size:13px;}
    .ux-nav button[aria-current='step']{color:#185e55;border-color:#185e55;}.ux-nav button:disabled{opacity:.55;cursor:not-allowed;}
    .ux-nav small{display:block;font-size:10px;letter-spacing:.07em;margin-bottom:5px;}
    .ux-section h2,.ux-welcome h2{font:400 36px/1.12 Georgia,serif;letter-spacing:-.025em;margin:6px 0 14px;}
    .ux-welcome{padding:28px 0 36px;max-width:740px;}.ux-welcome h2{font-size:46px;max-width:620px;}
    .ux-eyebrow{text-transform:uppercase;font-size:11px;letter-spacing:.12em;color:#185e55;}
    .ux-lead{color:#596a66;max-width:700px;margin-bottom:24px;}
    .ux-panel{background:#fffefa;border:1px solid #d9dfd8;border-radius:12px;padding:20px;margin-bottom:18px;}
    .ux-footer{display:flex;justify-content:space-between;gap:14px;border-top:1px solid #d9dfd8;margin-top:24px;padding-top:18px;}
    .ux-actions{display:flex;gap:10px;flex-wrap:wrap;margin:16px 0;align-items:center;}
    .ux-note{border-left:3px solid #185e55;padding:8px 12px;margin:12px 0;color:#596a66;font-size:13px;}
    .ux-muted,.help-block{font-size:13px;color:#596a66;}
    .dev-workspace{border-top:1px solid #d9dfd8;padding-top:18px;margin-top:18px;}
    .ux-scroll{overflow-x:auto;}
    .ux-info{padding:0 5px;color:#185e55;vertical-align:baseline;font-size:13px;text-decoration:none;}
    .ux-card-target{background:#f2f7f5;border:1px solid #c5dbd4;border-radius:10px;padding:16px;margin-bottom:18px;}
    .ux-kpi-strip{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px;margin-bottom:14px;}
    .ux-kpi-box{background:#ffffff;border:1px solid #000000;border-radius:6px;padding:12px 14px;}
    .ux-kpi-label{font-size:11px;text-transform:uppercase;letter-spacing:.06em;color:#262626;font-weight:700;margin-bottom:4px;}
    .ux-kpi-val{font-size:16px;font-weight:700;color:#000000;line-height:1.25;}
    .ux-kpi-sub{font-size:12px;color:#262626;margin-top:4px;line-height:1.35;}
    @media (max-width:768px){.ux-kpi-strip{grid-template-columns:1fr;}}
  ")), tags$style(HTML(build_aesthetic_css()))),
  tags$script(HTML("document.documentElement.setAttribute('lang', 'en'); Shiny.addCustomMessageHandler('open_details_id', function(id){ var el = document.getElementById(id); if(el) el.open = true; });")),
  tags$a(href = "#main-content", class = "skip-link", "Skip to main content"),
  div(
    class = "ux-shell",
    div(
      class = "ux-brand",
      div(h1("Sea Turtle Population Toolkit"), p("FROM RECORDS TO CONSERVATION DECISIONS")),
      div(
        checkboxInput("tech_details", "Show technical notation", FALSE)
      )
    ),
    uiOutput("ux_progress"),
    tags$div(`aria-live` = "polite", uiOutput("ux_global_status")),
    tags$main(
      id = "main-content",
      navset_hidden(
        id = "wizard_steps", selected = "setup_data",
        nav_panel(
          "1. Your data", value = "setup_data",
          ux_section(
            "Start with your nesting records.",
            "Upload a CSV, try an example, or take an instant guided tour with a preloaded -5%/yr declining population.",
            div(
              class = "ux-card-target", style = "display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;padding:12px 16px;margin-bottom:14px;",
              div(tags$b("First time here? "), span(class = "ux-muted", "Skip the 1–2 min model run and explore a 20-year declining leatherback example immediately.")),
              actionButton("start_walkthrough", "Take an instant guided tour (-5%/yr) →", class = "btn-primary btn-sm")
            ),
            fluidRow(
              column(
                4,
                div(
                  class = "ux-panel",
                  radioButtons("ux_data_source", "Data source", c("My spreadsheet (CSV)" = "upload", "Try an example" = "demo"), selected = "upload", inline = TRUE),
                  conditionalPanel(
                    "input.ux_data_source == 'demo'",
                    selectInput("ux_example_monitoring", "Example format", c("Monthly counts with gaps" = "monthly", "Annual counts" = "annual"), selected = "monthly")
                  ),
                  conditionalPanel(
                    "input.ux_data_source == 'upload'",
                    fileInput("uploaded_file", "Upload nesting file (.csv, .tsv, or .txt)", accept = c(".csv", ".tsv", ".txt")),
                    helpText("From Excel: File → Save As → CSV (columns: Year, Month, Site, Count)."),
                    uiOutput("column_mapping_ui"),
                    tags$details(
                      style = "margin-bottom: 8px;",
                      tags$summary("Advanced: how zeros (0) are handled"),
                      div(
                        style = "padding-top: 6px;",
                        radioButtons(
                          "zero_handling_mode",
                          tagList("Zero counts (0):", ux_info("Zero counts", "Trend models run on a log scale, which cannot take 0 directly. By default, 0s are treated as unmonitored (NA) and filled from your seasonal pattern.")),
                          c("Treat as unmonitored (NA)" = "na", "Small positive floor (0.5)" = "floor", "Strict error" = "strict"),
                          selected = "na"
                        )
                      )
                    )
                  ),
                  downloadButton("download_template", "Download example CSV", class = "btn-link btn-sm", style = "padding:0;"),
                  tags$details(
                    style = "margin-top: 8px;",
                    tags$summary("Resume a saved analysis (.rds)"),
                    div(style = "padding-top: 6px;",
                        fileInput("load_session_rds", "Upload saved session (.rds)", accept = ".rds"))
                  ),
                  uiOutput("timeframe_ui"),
                  uiOutput("period_override_ui")
                )
              ),
              column(
                8,
                tags$div(`aria-live` = "polite", uiOutput("data_health_card")),
                plotOutput("preview_annual_raw", height = "auto"),
                tags$details(tags$summary("Preview records"), div(class = "ux-scroll", tableOutput("data_preview_table_raw"))),
                tags$details(tags$summary("Monthly pattern & survey coverage"), plotOutput("preview_monthly_seasonality", height = "auto"), uiOutput("seasonality_recommendation"))
              )
            ),
            ux_back_next(NULL, NULL, "go_step_species", "Next: pick your turtle →")
          )
        ),
        nav_panel(
          "2. Your turtle", value = "setup_species",
          ux_section(
            "Pick your turtle.",
            "Species rates turn nest counts into female numbers and show how long conservation actions take to pay off.",
            div(
              class = "ux-panel",
              fluidRow(
                column(
                  8,
                  selectInput(
                    "parameter_preset", "Species profile",
                    choices = c(
                      setNames(names(SPECIES_PRESET_LIBRARY), vapply(SPECIES_PRESET_LIBRARY, `[[`, character(1), "label")),
                      "Enter my own values" = "custom"
                    ),
                    selected = "generic", width = "100%"
                  )
                ),
                column(
                  4,
                  div(style = "padding-top: 25px;",
                      actionButton("open_param_sources", "View parameter sources", class = "btn-outline-primary w-100"))
                )
              ),
              div(
                style = "display:flex;gap:16px;flex-wrap:wrap;margin-bottom:8px;font-size:13px;",
                actionButton("open_cf_calc", "Estimate CF from data", class = "btn-link btn-sm", style = "padding:0;"),
                actionButton("open_ri_calc", "Estimate RI from data", class = "btn-link btn-sm", style = "padding:0;"),
                actionButton("open_mark_import", "Import MARK / MSORD estimates", class = "btn-link btn-sm", style = "padding:0;")
              ),
              uiOutput("ux_biology_status"),
              tags$details(
                id = "biology_details", open = FALSE,
                style = "margin-top: 8px;",
                tags$summary(tags$b("Edit biology numbers (growth, breeding & survival)")),
                div(
                  style = "padding-top: 12px;",
                  fluidRow(
                    column(
                      4, h5("Breeding"),
                      ux_number("clutch_freq", "Nests per female per season (CF)", value = 4.0, step = 0.1,
                                tip = "Average number of clutches a nesting female lays in a single nesting season. Used to convert nest counts into female numbers."),
                      ux_number("remig_int", "Years between nesting seasons (RI)", value = 3.0, step = 0.1,
                                tip = "Remigration interval: average years between a female's nesting seasons (typically 2–4 years)."),
                      ux_number("pf", "Proportion female (0–1)", value = 0.65, max = 1,
                                tip = "Fraction of turtles that are female (e.g., 0.65–0.75). Only females are tracked in nesting-beach counts.")
                    ),
                    column(
                      4, h5("Growth & maturation"),
                      ux_number("linf", "Max average carapace length Linf (cm)", value = 100.0, step = 0.1,
                                tip = "Asymptotic straight carapace length from the von Bertalanffy growth curve."),
                      ux_number("k", "Growth rate (k)", value = 0.15, step = 0.001,
                                tip = "How quickly turtles approach Linf each year (von Bertalanffy k)."),
                      ux_number("tknot", "Growth age offset (t0, years)", value = -0.50, min = NA,
                                tip = "Theoretical age at length 0 in the growth equation (often slightly negative)."),
                      ux_number("lmat", "Size at 50% maturity (cm)", value = 90.0, step = 0.1,
                                tip = "Carapace length where roughly half of turtles have reached breeding maturity."),
                      ux_number("sig_mat", "Maturity transition width (cm)", value = 4.50, step = 0.1,
                                tip = "How gradually turtles mature around the 50% maturity size (smaller = sharper transition).")
                    ),
                    column(
                      4, h5("Survival"),
                      ux_number("ane_pj", "Annual juvenile survival (0–1)", value = 0.82, max = 1,
                                tip = "Probability a juvenile turtle survives one year (used to project immature turtles forward to adulthood)."),
                      ux_number("ane_pa", "Annual adult survival (0–1)", value = 0.90, max = 1,
                                tip = "Probability an adult female survives one year.")
                    )
                  )
                )
              )
            ),
            ux_back_next("back_step_data", "← Your data", "go_step_goal", "Next: what do you want to know? →")
          )
        ),
        nav_panel(
          "3. Your question", value = "setup_goal",
          ux_section(
            "What do you want to learn?",
            "Start with a quick answer or jump straight to management options—you can go deeper next.",
            div(
              class = "ux-panel", style = "max-width: 720px;",
              radioButtons(
                "user_goal", NULL,
                choices = c(
                  "Are our nests going up or down? (fastest — trend only)" = "trend",
                  "How many nesting females do we have? (trend + abundance)" = "abundance",
                  "What conservation actions or threats matter most? (full management brief)" = "actions"
                ),
                selected = "actions"
              ),
              tags$div(`aria-live` = "polite", style = "margin-top:12px;", uiOutput("sufficiency_precheck_ui")),
              div(
                class = "ux-actions", style = "margin-top: 12px; margin-bottom: 8px;",
                actionButton("run_model", "Analyze my data →", class = "btn-primary btn-lg")
              ),
              checkboxInput("high_precision_mode", tagList("High-precision mode (~4–8 min, for final reports)", ux_info("Precision mode", "Standard mode (~1–2 min) is great for exploring data and testing management options. Check this box for final publication-grade precision.")), FALSE),
              p(class = "ux-muted", style = "margin:0;", "Takes ~1–2 min: separates real population swings from survey noise and fills any gaps.")
            ),
            ux_back_next("back_step_species", "← Your turtle", NULL, NULL)
          )
        ),
        nav_panel(
          "4. Results", value = "results_view",
          ux_section(
            "What your records tell us.", "Past trend and current nesting females—before testing any future changes.",
            div(
              style = "display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:12px;",
              actionButton("back_to_setup", "← Edit data or species", class = "btn-outline-secondary btn-sm"),
              radioButtons(
                "results_goal_view", NULL,
                choices = c("Trend only" = "trend", "Trend & females" = "abundance"),
                selected = "abundance", inline = TRUE
              )
            ),
            tags$div(`aria-live` = "polite", uiOutput("ux_fit_status")),
            uiOutput("summary_stats"),
            uiOutput("marss_loo_recommendation_ui"),
            plotOutput("clean_baseline_plot", height = "380px"),
            div(
              class = "ux-actions", style = "margin-top:6px;",
              downloadButton("download_baseline", "Download trend plot", class = "btn-link"),
              downloadButton("download_session_rds", "Save session (.rds)", class = "btn-link")
            ),
            tags$details(
              class = "mt-2 mb-3", open = FALSE,
              tags$summary(tags$b("Model checks: Q vs. R, uncertainty & Geweke")),
              div(
                class = "dev-workspace",
                navset_card_tab(
                  id = "dev_tabs",
                  nav_panel(
                    "Q vs. R (Signal vs. Noise)",
                    tags$div(`aria-live` = "polite", uiOutput("qr_plain_takeaway_ui")),
                    plotOutput("qr_variance_plot", height = "260px"),
                    div(class = "ux-scroll", tableOutput("qr_summary_table"))
                  ),
                  nav_panel(
                    "Model reliability & Geweke",
                    div(
                      style = "display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;",
                      p(class = "ux-muted", style = "margin:0;", "Verifies independent runs agreed (R-hat), didn't drift (Geweke Z), and sampled cleanly."),
                      actionButton("open_diag_modal", "Learn what these checks mean", class = "btn-outline-primary btn-sm")
                    ),
                    uiOutput("convergence_plain_summary"),
                    div(class = "ux-scroll", tableOutput("dev_diagnostics")),
                    downloadButton("dev_download_diagnostics", "Download diagnostics CSV", class = "btn-link btn-sm")
                  ),
                  nav_panel(
                    "Uncertainty & spread",
                    div(
                      style = "display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;",
                      p(class = "ux-muted", style = "margin:0;", "Wider bars mean less certainty. Left of zero = declining; right of zero = growing."),
                      actionButton("open_unc_modal", "How to read this", class = "btn-outline-primary btn-sm")
                    ),
                    tags$div(`aria-live` = "polite", uiOutput("uncertainty_takeaway_ui")),
                    plotOutput("dev_posterior", height = "320px"),
                    tech_only(
                      p(class = "ux-muted", style = "margin-top:10px;", "Joint posterior draws (r, N_T, Q):"),
                      plotOutput("posterior_pairs_plot", height = "400px"),
                      uiOutput("covariance_interpretation_text")
                    )
                  ),
                  nav_panel(
                    "Beach-by-beach trends",
                    p(class = "ux-muted", "Compare each beach's individual trend against the combined regional trend."),
                    tableOutput("table_u"),
                    plotOutput("unified_trend_plot", height = "auto")
                  ),
                  nav_panel("Reference beach", uiOutput("reference_site_ui"))
                )
              )
            ),
            ux_back_next("back_to_goal", "← Your question", "go_step_actions", "Next: test actions & threats →")
          )
        ),
        nav_panel(
          "5. Actions", value = "actions_view",
          ux_section(
            "What can change the future?", "Review your management brief, then pick or build an option to compare.",
            uiOutput("step5_marss_site_banner"),
            tags$div(`aria-live` = "polite", uiOutput("step5_briefing_card")),
            tags$div(`aria-live` = "polite", uiOutput("step5_saved_bar")),
            tags$details(
              id = "step5_play_drawer",
              style = "margin-top: 12px;",
              tags$summary(tags$b("Play further: test custom actions or threats")),
              div(
                style = "padding-top: 12px;",
                div(
                  class = "ux-panel",
                  radioButtons(
                    "step5_pathway", NULL,
                    choices = c(
                      "Mix & match" = "goal_mixer",
                      "Uncertain threat" = "uncertain_threat",
                      "Exact numbers" = "exact_builder"
                    ),
                    selected = "goal_mixer", inline = TRUE
                  )
                ),
                conditionalPanel(
                  "input.step5_pathway == 'goal_mixer'",
                  div(
                    class = "ux-panel",
                    h4("Mix & match actions"),
                    p(class = "ux-muted", "Move the sliders to combine nests, yearlings, and adults."),
                    uiOutput("goal_mixer_sliders_ui"),
                    tags$div(`aria-live` = "polite", uiOutput("goal_mixer_progress_ui")),
                    div(
                      class = "ux-actions",
                      actionButton("save_goal_mix", "Test this mix →", class = "btn-primary"),
                      actionButton("reset_goal_mix", "Reset", class = "btn-outline-secondary")
                    )
                  )
                ),
                conditionalPanel(
                  "input.step5_pathway == 'uncertain_threat'",
                  div(
                    class = "ux-panel",
                    h4("Uncertain threat"),
                    p(class = "ux-muted", "Pick a rough range and direction to generate Low, Mid, and High futures."),
                    selectInput(
                      "unc_stage",
                      tagList("Which turtles are mostly affected?", ux_info("Life stage affected", "Adult females contribute immediately to nesting counts; younger turtles take years to mature, so losing juveniles shows up later.")),
                      choices = c(
                        "Mostly juveniles (~40% of max size)" = "0.40",
                        "Subadults (~75% of max size)" = "0.75",
                        "Nesting adults (~95% of max size)" = "0.95",
                        "Mixed ages (~65% of max size)" = "0.65"
                      ),
                      selected = "0.65"
                    ),
                    fluidRow(
                      column(6, numericInput("unc_low", "Low estimate (turtles/yr)", 5, min = 0, step = 1)),
                      column(6, numericInput("unc_high", "High estimate (turtles/yr)", 30, min = 0, step = 1))
                    ),
                    fluidRow(
                      column(6, selectInput(
                        "unc_mort", "Typical mortality per interaction",
                        choices = c("Low (~20%)" = "0.20", "Moderate (~50%)" = "0.50", "High (~85%)" = "0.85"),
                        selected = "0.50"
                      )),
                      column(6, selectInput(
                        "unc_trend", "How might this threat change over time?",
                        choices = c(
                          "Steady each year" = "steady",
                          "Gradually worsening (+50% over 15 yrs)" = "worsening",
                          "Phasing down (-50% over 15 yrs)" = "improving"
                        ),
                        selected = "steady"
                      ))
                    ),
                    tags$div(`aria-live` = "polite", uiOutput("unc_threat_preview")),
                    div(
                      class = "ux-actions",
                      actionButton("generate_unc_fan", "Generate Low / Mid / High scenarios →", class = "btn-primary")
                    )
                  )
                ),
                conditionalPanel(
                  "input.step5_pathway == 'exact_builder'",
                  div(
                    class = "ux-panel",
                    h4("What to evaluate"),
                    radioButtons(
                      "pva_mode", NULL,
                      choices = c(
                        "Threats (e.g., bycatch, vessel strikes, harvest)" = "mode_threat",
                        "Conservation actions (e.g., nest protection, headstarting)" = "mode_action",
                        "Both together (test conservation vs. threat)" = "mode_portfolio"
                      ),
                      selected = character(0)
                    )
                  ),
                  conditionalPanel(
                    "input.pva_mode == 'mode_threat' || input.pva_mode == 'mode_action' || input.pva_mode == 'mode_portfolio'",
                    div(
                      class = "ux-panel",
                      h4("Details"),
                      conditionalPanel("input.pva_mode == 'mode_threat'", ux_threat_ui()),
                      conditionalPanel("input.pva_mode == 'mode_action'", ux_action_ui()),
                      conditionalPanel("input.pva_mode == 'mode_portfolio'", ux_portfolio_ui()),
                      conditionalPanel("input.pva_mode == 'mode_threat' || input.pva_mode == 'mode_portfolio'", ux_uncertainty_ui())
                    )
                  ),
                  conditionalPanel(
                    "input.pva_mode == 'mode_threat' || (input.pva_mode == 'mode_action' && input.action_type && input.action_type.length > 0) || (input.pva_mode == 'mode_portfolio' && input.portfolio_active && input.portfolio_active.length > 0)",
                    div(
                      class = "ux-panel",
                      h4("Name & save"),
                      textInput("ux_scenario_name", "Option name (auto-filled; edit anytime)", placeholder = "Auto-named from your entries"),
                      uiOutput("ux_scenario_review"),
                      div(class = "ux-actions", actionButton("ux_save_scenario", "Save option", class = "btn-primary"), actionButton("ux_new_scenario", "Start another option", class = "btn-outline-secondary")),
                      tags$div(`aria-live` = "polite", uiOutput("ux_editor_status"))
                    )
                  )
                )
              )
            ),
            tags$details(
              open = FALSE,
              style = "margin-top: 12px;",
              tags$summary("Optional: forecast length, climate & population limits"),
              div(
                style = "padding-top: 10px;",
                fluidRow(
                  column(4, selectInput("pva_site_filter", "Population", c("All Beaches (Regional Total)"))),
                  column(4, sliderInput("pva_years", "Years into the future", 10, 100, 30, step = 10)),
                  column(4, radioButtons("sim_run_preset", "Simulation runs:", c("Fast (250)" = "250", "Reference (1,000)" = "1000", "Custom" = "custom"), selected = "250", inline = TRUE))
                ),
                fluidRow(
                  column(4, checkboxInput("take_density_dependent", tagList("Scale impacts with population size", ux_info("Proportional scaling", "When checked, annual threats and conservation gains scale up or down proportionally with population size (N_t / N_0), rather than removing or adding a fixed number even if the population shrinks.")), TRUE)),
                  column(4, numericInput("carrying_capacity", tagList("Carrying capacity ceiling (0 = uncapped)", ux_info("Carrying capacity", "Optional maximum number of annual nesting females the habitat can support. Leave at 0 for no upper cap.")), 0, min = 0, step = 50)),
                  column(4, numericInput("quasi_ext_threshold", tagList("Critical low threshold (nesters)", ux_info("Quasi-extinction threshold", "The low-abundance warning level (annual nesting females) used to calculate risk in the comparison table.")), 20, min = 1, step = 5))
                ),
                fluidRow(
                  column(6, selectInput(
                    "climate_stress_mode",
                    tagList("Climate stress on beach (warming sand)", ux_info("Climate stress", "Models gradual declines in hatchling emergence and net population productivity over the next 30 years due to beach warming or habitat loss.")),
                    choices = c(
                      "None (current conditions)" = "none",
                      "Moderate (-15% emergence over 30 yrs)" = "moderate",
                      "Severe (-30% emergence over 30 yrs)" = "severe"
                    ),
                    selected = "none"
                  )),
                  column(6, conditionalPanel("input.sim_run_preset == 'custom'", numericInput("pva_sims", "Custom simulation count:", 250, min = 50, max = 50000, step = 50)))
                )
              )
            ),
            ux_methods_ui(),
            ux_back_next("back_to_results_view", "← What we learned", "go_compare_from_actions", "Compare futures →")
          )
        ),
        nav_panel(
          "6. Compare", value = "results",
          ux_section(
            "Compare possible futures.", "Switch tabs below without scrolling to inspect the chart, table, costs, or sensitivity checks.",
            checkboxGroupInput("ux_compare_ids", "Options to include", choices = character(0), inline = TRUE),
            div(
              class = "ux-actions",
              actionButton("ux_run_comparison", "Re-run comparison", class = "btn-primary"),
              actionButton("ux_back_scenarios", "← Test another action", class = "btn-outline-secondary"),
              actionButton("open_compare_modal", "Help me interpret this", class = "btn-outline-primary")
            ),
            uiOutput("ux_result_status"),
            navset_card_tab(
              id = "compare_tabs",
              nav_panel(
                "1. Outlook chart",
                radioButtons(
                  "proj_band_mode",
                  tagList("Uncertainty band:", ux_info("Uncertainty bands", "50% shows the middle half of simulated futures (25th–75th percentile). 95% shows nearly all simulated futures, which can be very wide if year-to-year swings are large.")),
                  c("95% range" = "95", "50% likely range" = "50", "Off" = "off"),
                  selected = "95", inline = TRUE
                ),
                plotOutput("step5_dynamic_plot", height = "420px"),
                div(
                  style = "display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-top:6px;",
                  p(class = "ux-muted", style = "margin:0;", "Solid line = median annual nesting females (multiply by CF for nests). Left of dashed line = past estimates."),
                  downloadButton("download_projection_plot", "Download chart", class = "btn-link btn-sm")
                )
              ),
              nav_panel(
                "2. Comparison table & costs",
                div(class = "ux-scroll", tableOutput("ux_comparison_table")),
                tags$details(
                  open = FALSE,
                  style = "margin: 8px 0 10px 0;",
                  tags$summary(tags$b("Optional: add action costs ($/yr per unit)")),
                  div(
                    class = "ux-panel", style = "margin-top: 8px;",
                    fluidRow(
                      column(4, numericInput("cost_per_nest", "Cost per protected nest ($)", 0, min = 0, step = 5)),
                      column(4, numericInput("cost_per_yr1", "Cost per headstarted yearling ($)", 0, min = 0, step = 10)),
                      column(4, numericInput("cost_per_adult", "Cost per adult death averted ($)", 0, min = 0, step = 100))
                    ),
                    p(class = "ux-muted", style = "margin:0;", "Leave at 0 to hide cost columns; enter any unit cost to see annual budget and cost per female gained.")
                  )
                ),
                div(
                  class = "ux-actions", style = "margin-top:6px;",
                  downloadButton("download_brief_html", "Download 1-page Management Brief (HTML)", class = "btn-primary btn-sm"),
                  downloadButton("download_projection_summary", "Download results CSV", class = "btn-link btn-sm"),
                  downloadButton("download_session_rds_cmp", "Save session (.rds)", class = "btn-link btn-sm")
                )
              ),
              nav_panel(
                "3. Sensitivity checks",
                fluidRow(
                  column(6, selectInput("sens_scenario_id", "Saved option to stress-test", choices = character(0))),
                  column(6, radioButtons("sens_pct", "Test assumption uncertainty", c("±10%" = "0.10", "±20%" = "0.20"), selected = "0.10", inline = TRUE))
                ),
                navset_tab(
                  nav_panel(
                    "Biological assumptions",
                    p(class = "ux-muted", "Tests ±10% or ±20% changes in survival and breeding to show which assumption has the biggest effect."),
                    actionButton("run_sens_tornado", "Run biological check", class = "btn-outline-primary btn-sm mb-2"),
                    uiOutput("sens_tornado_takeaway"),
                    plotOutput("sens_tornado_plot", height = "380px")
                  ),
                  nav_panel(
                    "Effort & population scaling",
                    div(
                      class = "ux-note", style = "margin-top:4px;margin-bottom:10px;",
                      tags$b("Two practical questions tested here: "),
                      tags$ul(
                        style = "margin:4px 0 0 18px;padding:0;",
                        tags$li(tags$b("Population scaling (Proportional vs. Constant): "), "If a population shrinks by half, does your threat or action stay a fixed number every year (Constant), or shrink proportionally with population size (Proportional N_t/N_0)?"),
                        tags$li(tags$b("Effort (50% / 100% / 150%): "), "How much does the 30-year outlook change if you only achieve half your target effort (50%) or scale up by half (150%)?")
                      )
                    ),
                    actionButton("run_sens_mgmt", "Run effort & scaling check", class = "btn-outline-primary btn-sm mb-2"),
                    tags$div(`aria-live` = "polite", uiOutput("sens_mgmt_takeaway")),
                    plotOutput("sens_mgmt_plot", height = "360px"),
                    div(class = "ux-scroll", tableOutput("sens_mgmt_table"))
                  )
                )
              )
            )
          )
        )
      )
    )
  )
)

# =====================================================================
# SERVER ENGINE
# =====================================================================

server <- function(input, output, session) {
  user_state <- reactiveValues(data_mode = "upload", walkthrough_df = NULL)
  vault <- reactiveValues(fit = NULL, marss = NULL, sep_fits = NULL, step5_summary = NULL, step5_raw = NULL)
  ux <- reactiveValues(scenarios = list(), next_id = 1L, loaded_threat = NULL, loaded_action = NULL, fit_signature = NULL, last_auto_name = "", editing_id = NULL)
  
  observeEvent(input$go_step_species, { nav_select("wizard_steps", "setup_species") })
  observeEvent(input$back_step_data, { nav_select("wizard_steps", "setup_data") })
  observeEvent(input$go_step_goal, { nav_select("wizard_steps", "setup_goal") })
  observeEvent(input$back_step_species, { nav_select("wizard_steps", "setup_species") })
  observeEvent(input$back_to_setup, { nav_select("wizard_steps", "setup_data") })
  observeEvent(input$back_to_goal, { nav_select("wizard_steps", "setup_goal") })
  observeEvent(input$go_step_actions, { nav_select("wizard_steps", "actions_view") })
  observeEvent(input$back_to_results_view, { nav_select("wizard_steps", "results_view") })
  observeEvent(input$go_compare_from_actions, {
    nav_select("wizard_steps", "results")
    if (!is.null(vault$fit)) run_comparison_engine()
  })
  observeEvent(input$ux_back_scenarios, { nav_select("wizard_steps", "actions_view") })
  observeEvent(input$ux_nav, { nav_select("wizard_steps", input$ux_nav) })
  observeEvent(input$user_goal, {
    if (input$user_goal %in% c("trend", "abundance")) {
      updateRadioButtons(session, "results_goal_view", selected = input$user_goal)
    } else {
      updateRadioButtons(session, "results_goal_view", selected = "abundance")
    }
  }, ignoreInit = TRUE)
  
  observeEvent(input$ux_data_source, { user_state$data_mode <- input$ux_data_source })
  observeEvent(input$uploaded_file, {
    user_state$data_mode <- "upload"
    updateRadioButtons(session, "ux_data_source", selected = "upload")
  }, ignoreInit = TRUE)
  
  output$ux_welcome_download <- downloadHandler(
    filename = "monitoring_monthly_example.csv",
    content = function(file) write.csv(ux_example_csv("monthly"), file, row.names = FALSE, na = "")
  )
  output$download_template <- downloadHandler(
    filename = function() paste0("monitoring_", input$ux_example_monitoring %||% "annual", "_example.csv"),
    content = function(file) write.csv(ux_example_csv(input$ux_example_monitoring %||% "annual"), file, row.names = FALSE, na = "")
  )
  output$download_threat_template <- downloadHandler(
    filename = "threat_schedule_example.csv",
    content = function(file) write.csv(ux_example_csv("threat"), file, row.names = FALSE, na = "")
  )
  
  observeEvent(input$sim_run_preset, {
    if (input$sim_run_preset != "custom") {
      updateNumericInput(session, "pva_sims", value = as.integer(input$sim_run_preset))
    }
  })
  
  observeEvent(input$parameter_preset, {
    key <- input$parameter_preset %||% "custom"
    if (key %in% names(SPECIES_PRESET_LIBRARY)) {
      pr <- SPECIES_PRESET_LIBRARY[[key]]
      updateNumericInput(session, "clutch_freq", value = pr$cf)
      updateNumericInput(session, "remig_int", value = pr$ri)
      updateNumericInput(session, "pf", value = pr$pf)
      updateNumericInput(session, "linf", value = pr$linf)
      updateNumericInput(session, "k", value = pr$k)
      updateNumericInput(session, "tknot", value = pr$t0)
      updateNumericInput(session, "lmat", value = pr$lmat)
      updateNumericInput(session, "sig_mat", value = pr$sig_mat)
      updateNumericInput(session, "ane_pj", value = pr$pj)
      updateNumericInput(session, "ane_pa", value = pr$pa)
      updateNumericInput(session, "threat_mean_len", value = pr$threat_len)
      updateNumericInput(session, "portfolio_threat_mean_len", value = pr$threat_len)
      updateNumericInput(session, "override_eggs", value = pr$eggs)
      updateNumericInput(session, "portfolio_eggs", value = pr$eggs)
      updateNumericInput(session, "action_protected_emergence", value = pr$em_1)
      updateNumericInput(session, "portfolio_protected_emergence", value = pr$em_1)
      updateNumericInput(session, "override_syr1", value = pr$syr1)
      updateNumericInput(session, "portfolio_year1", value = pr$syr1)
    }
  })
  
  parameter_sources_df <- reactive({
    key <- input$parameter_preset %||% "custom"
    pr <- if (key %in% names(SPECIES_PRESET_LIBRARY)) SPECIES_PRESET_LIBRARY[[key]] else NULL
    keys <- c("cf", "ri", "pf", "linf", "k", "t0", "lmat", "sig_mat", "pj", "pa", "eggs", "em_1", "syr1")
    names_lbl <- c(
      "Nests per female per season (CF)", "Years between nesting seasons (RI)",
      "Proportion female (pf)", "Max average length (Linf, cm)",
      "Growth rate (k, /yr)", "Growth age offset (t0, yr)",
      "Size at 50% maturity (Lmat, cm)", "Maturity transition width (cm)",
      "Annual juvenile survival (pj)", "Annual adult survival (pa)",
      "Eggs per nest (CS)", "Protected emergence (0-1)", "First-year survival (phi_yr1)"
    )
    cur_vals <- c(
      input$clutch_freq, input$remig_int, input$pf, input$linf,
      input$k, input$tknot, input$lmat, input$sig_mat,
      input$ane_pj, input$ane_pa,
      input$override_eggs %||% NA_real_,
      input$action_protected_emergence %||% NA_real_,
      input$override_syr1 %||% NA_real_
    )
    if (is.null(pr)) {
      return(data.frame(
        Parameter = names_lbl,
        `Current value` = round(as.numeric(cur_vals), 4),
        Status = "User-entered",
        `Source / Reference` = "Custom value supplied by user",
        check.names = FALSE, stringsAsFactors = FALSE
      ))
    }
    pre_vals <- vapply(keys, function(k) as.numeric(pr[[k]]), numeric(1))
    statuses <- vapply(seq_along(keys), function(i) {
      cv <- as.numeric(cur_vals[i]); pv <- pre_vals[i]
      if (is.finite(cv) && is.finite(pv) && abs(cv - pv) > 1e-4) {
        "Edited by user"
      } else {
        pr$sources[[keys[i]]][1]
      }
    }, character(1))
    refs <- vapply(seq_along(keys), function(i) {
      cv <- as.numeric(cur_vals[i]); pv <- pre_vals[i]
      base_ref <- pr$sources[[keys[i]]][2]
      if (is.finite(cv) && is.finite(pv) && abs(cv - pv) > 1e-4) {
        sprintf("Modified from %g (%s)", pv, base_ref)
      } else {
        base_ref
      }
    }, character(1))
    data.frame(
      Parameter = names_lbl,
      `Current value` = round(as.numeric(cur_vals), 4),
      Status = statuses,
      `Source / Reference` = refs,
      check.names = FALSE, stringsAsFactors = FALSE
    )
  })
  
  output$param_sources_table <- renderTable({
    parameter_sources_df()
  }, striped = TRUE, rownames = FALSE)
  
  output$download_param_sources <- downloadHandler(
    filename = function() {
      key <- input$parameter_preset %||% "custom"
      paste0("sea_turtle_parameter_sources_", key, ".csv")
    },
    content = function(file) write.csv(parameter_sources_df(), file, row.names = FALSE)
  )
  
  observeEvent(input$open_param_sources, {
    key <- input$parameter_preset %||% "custom"
    ttl <- if (key %in% names(SPECIES_PRESET_LIBRARY)) SPECIES_PRESET_LIBRARY[[key]]$label else "Custom biology"
    showModal(modalDialog(
      title = paste("Parameter sources —", ttl),
      size = "l",
      p(class = "ux-muted", "Published values come from NMFS/USFWS ESA Status Reviews, 5-Year Reviews, Recovery Plans, and peer-reviewed studies. Provisional defaults are placeholders where a population-specific estimate is not yet available."),
      div(class = "ux-scroll", tableOutput("param_sources_table")),
      easyClose = TRUE,
      footer = tagList(
        downloadButton("download_param_sources", "Download sources CSV", class = "btn-outline-primary"),
        modalButton("Close")
      )
    ))
  })
  
  # --- CF & RI CALCULATOR POP-UPS (STEP 3) ---
  cf_calc_state <- reactiveValues(val = NA_real_)
  ri_calc_state <- reactiveValues(val = NA_real_)
  external_se <- reactiveValues(cf_sd = 0.0, ri_sd = 0.0, pa_sd = 0.0, pj_sd = 0.0)
  
  observeEvent(input$open_mark_import, {
    showModal(modalDialog(
      title = "Import Program MARK / MSORD or Telemetry Estimates",
      size = "m",
      p(class = "ux-muted", "Nest counts alone cannot estimate survival or correct for missed tags. Enter bias-corrected values (and optional SE) from mark-recapture or telemetry."),
      fluidRow(
        column(6, numericInput("mark_cf_mean", "Clutch frequency (CF) mean", input$clutch_freq %||% 4.0, min = 1, step = 0.1)),
        column(6, numericInput("mark_cf_se", "CF standard error (SE, 0 = fixed)", external_se$cf_sd %||% 0, min = 0, step = 0.05))
      ),
      fluidRow(
        column(6, numericInput("mark_ri_mean", "Remigration interval (RI) mean", input$remig_int %||% 3.0, min = 1, step = 0.1)),
        column(6, numericInput("mark_ri_se", "RI standard error (SE)", external_se$ri_sd %||% 0, min = 0, step = 0.05))
      ),
      fluidRow(
        column(6, numericInput("mark_pa_mean", "Adult survival (0–1)", input$ane_pa %||% 0.90, min = 0.01, max = 0.999, step = 0.01)),
        column(6, numericInput("mark_pj_mean", "Juvenile survival (0–1)", input$ane_pj %||% 0.82, min = 0.01, max = 0.999, step = 0.01))
      ),
      p(class = "ux-muted", style = "margin-bottom:0;", "When CF SE > 0, that uncertainty is carried straight into your nesting-female abundance estimate."),
      easyClose = TRUE,
      footer = tagList(modalButton("Cancel"), actionButton("apply_mark_import", "Apply estimates", class = "btn-primary"))
    ))
  })
  
  observeEvent(input$apply_mark_import, {
    if (is.finite(input$mark_cf_mean) && input$mark_cf_mean >= 1) updateNumericInput(session, "clutch_freq", value = input$mark_cf_mean)
    if (is.finite(input$mark_ri_mean) && input$mark_ri_mean >= 1) updateNumericInput(session, "remig_int", value = input$mark_ri_mean)
    if (is.finite(input$mark_pa_mean) && input$mark_pa_mean > 0 && input$mark_pa_mean < 1) updateNumericInput(session, "ane_pa", value = input$mark_pa_mean)
    if (is.finite(input$mark_pj_mean) && input$mark_pj_mean > 0 && input$mark_pj_mean < 1) updateNumericInput(session, "ane_pj", value = input$mark_pj_mean)
    external_se$cf_sd <- max(0, as.numeric(input$mark_cf_se %||% 0))
    external_se$ri_sd <- max(0, as.numeric(input$mark_ri_se %||% 0))
    removeModal()
    showNotification(
      if (external_se$cf_sd > 0) sprintf("Applied MARK/MSORD estimates (CF SE = %.2f will be propagated into abundance).", external_se$cf_sd)
      else "Applied MARK/MSORD estimates.",
      type = "message"
    )
  })
  
  observeEvent(input$open_cf_calc, {
    showModal(modalDialog(
      title = "Estimate Clutch Frequency (CF)",
      size = "l",
      p(class = "ux-muted", "Here are the three standard ways to estimate nests per female per season (CF). Choose the one that matches the data you have:"),
      radioButtons(
        "cf_method", NULL,
        choices = c(
          "1. Season totals — Do you have total nests & unique tagged females seen?" = "totals",
          "2. Tagged-female CSV — Do you have a spreadsheet of tagged females & dates/nests?" = "csv",
          "3. Satellite telemetry or genetic sampling — Do you have per-female clutch counts?" = "direct"
        ),
        selected = "totals"
      ),
      conditionalPanel(
        "input.cf_method == 'totals'",
        div(
          class = "ux-panel",
          fluidRow(
            column(6, numericInput("cf_tot_nests", "Total nests counted in season", 220, min = 1, step = 1)),
            column(6, numericInput("cf_tot_females", "Unique tagged females seen", 40, min = 1, step = 1))
          ),
          p(class = "ux-muted", style = "margin-bottom:0;", "Guardrail: This ratio is reliable only when patrols see nearly every female and nest (saturation tagging). If females nest elsewhere or are missed, this can underestimate CF.")
        )
      ),
      conditionalPanel(
        "input.cf_method == 'csv'",
        div(
          class = "ux-panel",
          p("Upload a CSV with ", tags$code("Female_ID"), " and either ", tags$code("Nests_Observed"), ", one row per nesting ", tags$code("Date"), ", or ", tags$code("First_Seen_Date"), " & ", tags$code("Last_Seen_Date"), " (plus optional ", tags$code("Season"), ")."),
          fluidRow(
            column(8, fileInput("cf_csv_file", "Upload tagged-female CSV", accept = c(".csv", ".tsv", ".txt"))),
            column(4, numericInput("cf_internesting_days", "Internesting interval (days)", 12, min = 5, max = 30, step = 1))
          ),
          downloadButton("download_cf_example", "Download example CF CSV", class = "btn-link btn-sm")
        )
      ),
      conditionalPanel(
        "input.cf_method == 'direct'",
        div(
          class = "ux-panel",
          textInput("cf_direct_vals", "Enter clutch counts per tracked/sampled female (comma-separated)", value = "4, 5, 6, 5, 7, 5"),
          p(class = "ux-muted", style = "margin-bottom:0;", "Satellite telemetry and genetic nest-assignment studies avoid missed-nest bias on the beach.")
        )
      ),
      tags$div(`aria-live` = "polite", uiOutput("cf_calc_result_ui")),
      easyClose = TRUE,
      footer = tagList(
        modalButton("Cancel"),
        actionButton("apply_cf_calc", "Use this CF", class = "btn-primary")
      )
    ))
  })
  
  output$download_cf_example <- downloadHandler(
    filename = "cf_tagged_females_example.csv",
    content = function(file) {
      df_ex <- data.frame(
        Female_ID = paste0("F", 1:8),
        Season = 2024,
        Nests_Observed = c(4, 5, 3, 6, 4, 5, 4, 5),
        First_Seen_Date = as.Date("2024-05-01") + c(0, 3, 5, 1, 7, 2, 4, 6),
        Last_Seen_Date = as.Date("2024-05-01") + c(40, 52, 29, 61, 43, 50, 39, 51)
      )
      write.csv(df_ex, file, row.names = FALSE)
    }
  )
  
  output$cf_calc_result_ui <- renderUI({
    m <- input$cf_method %||% "totals"
    cf_calc_state$val <- NA_real_
    if (m == "totals") {
      nests <- as.numeric(input$cf_tot_nests)
      fems <- as.numeric(input$cf_tot_females)
      if (!is.finite(nests) || !is.finite(fems) || nests <= 0 || fems <= 0) {
        return(div(class = "alert alert-warning", "Enter positive numbers for both nests and females."))
      }
      val <- nests / fems
      cf_calc_state$val <- round(val, 2)
      div(class = "ux-note", sprintf("Estimated CF = %.2f nests per female (%g nests / %g females).", val, nests, fems))
    } else if (m == "direct") {
      raw_txt <- input$cf_direct_vals %||% ""
      nums <- suppressWarnings(as.numeric(trimws(unlist(strsplit(raw_txt, "[,;\\s]+")))))
      nums <- nums[is.finite(nums) & nums > 0]
      if (length(nums) == 0L) {
        return(div(class = "alert alert-warning", "Enter at least one positive clutch count (e.g., 4, 5, 6)."))
      }
      val <- mean(nums)
      sd_v <- if (length(nums) > 1L) sd(nums) else 0
      cf_calc_state$val <- round(val, 2)
      div(class = "ux-note", sprintf("Estimated CF = %.2f +/- %.2f nests per female (n = %d females).", val, sd_v, length(nums)))
    } else {
      if (is.null(input$cf_csv_file)) {
        return(div(class = "ux-muted", "Upload a CSV above to calculate CF."))
      }
      df <- tryCatch(read_uploaded_table(input$cf_csv_file$datapath), error = function(e) e)
      if (inherits(df, "error")) return(div(class = "alert alert-danger", conditionMessage(df)))
      nms <- tolower(names(df))
      names(df) <- nms
      id_col <- intersect(c("female_id", "turtle_id", "id", "tag", "tag_id"), nms)[1]
      if (is.na(id_col)) return(div(class = "alert alert-warning", "Could not find a Female_ID (or Tag_ID) column."))
      nest_col <- intersect(c("nests_observed", "nests", "clutches", "count"), nms)[1]
      first_col <- intersect(c("first_seen_date", "first_date", "first_seen"), nms)[1]
      last_col <- intersect(c("last_seen_date", "last_date", "last_seen"), nms)[1]
      season_col <- intersect(c("season", "year"), nms)[1]
      date_col <- intersect(c("date", "nesting_date", "obs_date"), nms)[1]
      
      obs_cf <- NA_real_; stopover_cf <- NA_real_; n_fems <- 0L
      if (!is.na(nest_col)) {
        vals <- suppressWarnings(as.numeric(df[[nest_col]]))
        vals <- vals[is.finite(vals) & vals > 0]
        if (length(vals) > 0L) {
          obs_cf <- mean(vals)
          n_fems <- length(vals)
        }
      } else if (!is.na(date_col) || !is.na(season_col)) {
        grp <- if (!is.na(season_col)) paste(df[[id_col]], df[[season_col]]) else as.character(df[[id_col]])
        tab <- as.numeric(table(grp))
        obs_cf <- mean(tab)
        n_fems <- length(tab)
      }
      
      if (!is.na(first_col) && !is.na(last_col)) {
        d1 <- suppressWarnings(as.Date(as.character(df[[first_col]])))
        d2 <- suppressWarnings(as.Date(as.character(df[[last_col]])))
        span <- as.numeric(d2 - d1)
        ok_span <- is.finite(span) & span >= 0
        if (any(ok_span)) {
          ii <- max(5, as.numeric(input$cf_internesting_days %||% 12))
          stopover_cf <- mean(1 + span[ok_span] / ii)
          if (!is.finite(obs_cf)) n_fems <- sum(ok_span)
        }
      }
      
      if (!is.finite(obs_cf) && !is.finite(stopover_cf)) {
        return(div(class = "alert alert-warning", "Upload needs Nests_Observed, First/Last_Seen_Date, or one row per nesting Date."))
      }
      use_val <- if (is.finite(stopover_cf)) stopover_cf else obs_cf
      cf_calc_state$val <- round(use_val, 2)
      msg_parts <- character(0)
      if (is.finite(obs_cf)) msg_parts <- c(msg_parts, sprintf("Mean observed clutches: %.2f (n = %d records)", obs_cf, n_fems))
      if (is.finite(stopover_cf)) msg_parts <- c(msg_parts, sprintf("Residency/stopover-adjusted CF: %.2f (using %g-day internesting interval)", stopover_cf, as.numeric(input$cf_internesting_days %||% 12)))
      div(class = "ux-note", paste(msg_parts, collapse = " · "), tags$br(), tags$b(sprintf("Will apply CF = %.2f", cf_calc_state$val)))
    }
  })
  
  observeEvent(input$apply_cf_calc, {
    req(is.finite(cf_calc_state$val), cf_calc_state$val > 0)
    updateNumericInput(session, "clutch_freq", value = cf_calc_state$val)
    removeModal()
    showNotification(sprintf("Updated CF to %.2f nests/female/season.", cf_calc_state$val), type = "message")
  })
  
  observeEvent(input$open_ri_calc, {
    showModal(modalDialog(
      title = "Estimate Remigration Interval (RI)",
      size = "l",
      p(class = "ux-muted", "Here are the three standard ways to estimate years between nesting seasons (RI). Choose the one that matches the data you have:"),
      radioButtons(
        "ri_method", NULL,
        choices = c(
          "1. Annual breeding rate — Do you know roughly what % of adult females nest each year?" = "rate",
          "2. Multi-year tag-recapture CSV — Do you have Female_ID & Season across multiple years?" = "csv",
          "3. Mark-recapture model summary — Do you have an estimated breeding probability (psi) from MARK/MSORD?" = "mark"
        ),
        selected = "rate"
      ),
      conditionalPanel(
        "input.ri_method == 'rate'",
        div(
          class = "ux-panel",
          numericInput("ri_pct_breeding", "Percent of adult females nesting in a typical year (%)", 33, min = 5, max = 100, step = 1),
          p(class = "ux-muted", style = "margin-bottom:0;", "RI is approximately 1 / annual breeding probability (e.g., 33% nesting per year -> RI ~ 3.0 years).")
        )
      ),
      conditionalPanel(
        "input.ri_method == 'csv'",
        div(
          class = "ux-panel",
          p("Upload a CSV with at least ", tags$code("Female_ID"), " and ", tags$code("Season"), " (or ", tags$code("Year"), ") covering multiple nesting seasons."),
          fileInput("ri_csv_file", "Upload tag-recapture CSV", accept = c(".csv", ".tsv", ".txt")),
          downloadButton("download_ri_example", "Download example RI CSV", class = "btn-link btn-sm"),
          p(class = "ux-muted", style = "margin-top:8px;margin-bottom:0;", "Bias check: Tag loss and mortality make observed intervals look shorter, while missed survey years make observed intervals look longer (NRC 2010; Casale & Ceriani 2020).")
        )
      ),
      conditionalPanel(
        "input.ri_method == 'mark'",
        div(
          class = "ux-panel",
          numericInput("ri_psi", "Estimated annual breeding probability (0–1)", 0.30, min = 0.05, max = 1.0, step = 0.01),
          p(class = "ux-muted", style = "margin-bottom:0;", "Open robust design (MSORD) estimates account for missed turtles and skipped breeding.")
        )
      ),
      tags$div(`aria-live` = "polite", uiOutput("ri_calc_result_ui")),
      easyClose = TRUE,
      footer = tagList(
        modalButton("Cancel"),
        actionButton("apply_ri_calc", "Use this RI", class = "btn-primary")
      )
    ))
  })
  
  output$download_ri_example <- downloadHandler(
    filename = "ri_tag_recapture_example.csv",
    content = function(file) {
      df_ex <- data.frame(
        Female_ID = c("F1","F1","F1","F2","F2","F3","F3","F3","F4","F4","F5","F5"),
        Season = c(2016, 2019, 2022, 2017, 2021, 2015, 2018, 2021, 2018, 2020, 2017, 2020)
      )
      write.csv(df_ex, file, row.names = FALSE)
    }
  )
  
  output$ri_calc_result_ui <- renderUI({
    m <- input$ri_method %||% "rate"
    ri_calc_state$val <- NA_real_
    if (m == "rate") {
      pct <- as.numeric(input$ri_pct_breeding)
      if (!is.finite(pct) || pct <= 0 || pct > 100) {
        return(div(class = "alert alert-warning", "Enter a percentage between 1 and 100."))
      }
      val <- 100 / pct
      ri_calc_state$val <- round(val, 2)
      div(class = "ux-note", sprintf("Estimated RI = %.2f years (from %.0f%% annual breeding rate).", val, pct))
    } else if (m == "mark") {
      psi <- as.numeric(input$ri_psi)
      if (!is.finite(psi) || psi <= 0 || psi > 1) {
        return(div(class = "alert alert-warning", "Enter a probability between 0.05 and 1.0."))
      }
      val <- 1 / psi
      ri_calc_state$val <- round(val, 2)
      div(class = "ux-note", sprintf("Estimated RI = %.2f years (from psi = %.2f).", val, psi))
    } else {
      if (is.null(input$ri_csv_file)) {
        return(div(class = "ux-muted", "Upload a multi-year tag-recapture CSV above to calculate RI."))
      }
      df <- tryCatch(read_uploaded_table(input$ri_csv_file$datapath), error = function(e) e)
      if (inherits(df, "error")) return(div(class = "alert alert-danger", conditionMessage(df)))
      nms <- tolower(names(df))
      names(df) <- nms
      id_col <- intersect(c("female_id", "turtle_id", "id", "tag", "tag_id"), nms)[1]
      yr_col <- intersect(c("season", "year"), nms)[1]
      if (is.na(id_col) || is.na(yr_col)) {
        return(div(class = "alert alert-warning", "Could not find Female_ID and Season (or Year) columns."))
      }
      df_sub <- data.frame(id = as.character(df[[id_col]]), yr = suppressWarnings(as.integer(df[[yr_col]])), stringsAsFactors = FALSE)
      df_sub <- df_sub[!is.na(df_sub$id) & nzchar(df_sub$id) & is.finite(df_sub$yr), , drop = FALSE]
      df_sub <- unique(df_sub)
      gaps <- unlist(lapply(split(df_sub$yr, df_sub$id), function(yrs) {
        yrs <- sort(unique(yrs))
        if (length(yrs) >= 2L) diff(yrs) else numeric(0)
      }))
      gaps <- gaps[is.finite(gaps) & gaps >= 1]
      if (length(gaps) == 0L) {
        return(div(class = "alert alert-warning", "No multi-year recaptures found (each female needs sightings in at least 2 different seasons)."))
      }
      val <- mean(gaps)
      ri_calc_state$val <- round(val, 2)
      div(
        class = "ux-note",
        sprintf("Observed mean RI = %.2f years (median %.1f yr; range %d–%d yr across %d return intervals).",
                val, median(gaps), min(gaps), max(gaps), length(gaps))
      )
    }
  })
  
  observeEvent(input$apply_ri_calc, {
    req(is.finite(ri_calc_state$val), ri_calc_state$val >= 1)
    updateNumericInput(session, "remig_int", value = ri_calc_state$val)
    removeModal()
    showNotification(sprintf("Updated RI to %.2f years.", ri_calc_state$val), type = "message")
  })
  
  uploaded_raw_df <- reactive({
    req(input$uploaded_file)
    read_uploaded_table(input$uploaded_file$datapath)
  })
  
  output$column_mapping_ui <- renderUI({
    req(identical(user_state$data_mode, "upload"), input$uploaded_file)
    df <- tryCatch(uploaded_raw_df(), error = function(e) NULL)
    if (is.null(df) || ncol(df) == 0L) return(NULL)
    cols <- names(df)
    g <- guess_monitoring_mapping(df)
    opt_cols <- c("(None)" = ".none", setNames(cols, cols))
    site_opt_cols <- c("(Single site)" = ".none", setNames(cols, cols))
    
    tags$details(
      open = TRUE,
      tags$summary(tags$b("Column mapping (auto-detected — adjust if needed)")),
      div(
        style = "padding-top: 8px;",
        radioButtons(
          "map_layout", "Table layout",
          choices = c("Wide by site (1 col/beach)" = "wide_site", "Wide by month (1 col/month)" = "wide_month", "Long (Year, Site, Count)" = "long"),
          selected = g$layout
        ),
        selectInput("map_year_col", "Year / Season column", choices = opt_cols, selected = g$year_col %||% ".none"),
        selectInput("map_month_col", "Month column (optional)", choices = opt_cols, selected = g$month_col %||% ".none"),
        conditionalPanel(
          "input.map_year_col == '.none'",
          selectInput("map_date_col", "Date column (if no Year column)", choices = opt_cols, selected = g$date_col %||% ".none")
        ),
        conditionalPanel(
          "input.map_layout == 'long'",
          selectInput("map_site_col", "Site / Beach column", choices = site_opt_cols, selected = g$site_col %||% ".none"),
          selectInput("map_count_col", "Nest count column", choices = opt_cols, selected = g$count_col %||% ".none"),
          selectInput("map_mon_col", "Monitored flag column (optional)", choices = opt_cols, selected = g$mon_col %||% ".none"),
          selectInput("map_effort_col", "Survey effort column (optional)", choices = opt_cols, selected = g$effort_col %||% ".none"),
          conditionalPanel("input.map_effort_col && input.map_effort_col != '.none'", checkboxInput("standardize_by_effort", "Standardize counts by effort (Count / Effort)", FALSE))
        ),
        conditionalPanel(
          "input.map_layout == 'wide_site'",
          selectizeInput("map_wide_site_cols", "Beach / Site count columns", choices = cols, selected = g$wide_site_cols, multiple = TRUE)
        ),
        conditionalPanel(
          "input.map_layout == 'wide_month'",
          selectInput("map_wm_site_col", "Site / Beach column (optional)", choices = site_opt_cols, selected = g$site_col %||% ".none"),
          selectizeInput("map_wide_month_cols", "Month count columns", choices = cols, selected = g$wide_month_cols, multiple = TRUE)
        )
      )
    )
  })
  
  raw_ingested_data <- reactive({
    if (identical(user_state$data_mode, "walkthrough") && !is.null(user_state$walkthrough_df)) {
      return(user_state$walkthrough_df)
    }
    if (identical(user_state$data_mode, "demo")) {
      df_demo <- ux_example_csv(input$ux_example_monitoring %||% "annual")
      attr(df_demo, "detected_format") <- paste0("Synthetic ", input$ux_example_monitoring %||% "annual")
      attr(df_demo, "n_zeros_handled") <- 0L
      return(df_demo)
    }
    req(input$uploaded_file)
    df <- uploaded_raw_df()
    mapping <- if (!is.null(input$map_layout)) {
      list(
        layout = input$map_layout,
        year_col = input$map_year_col,
        month_col = input$map_month_col,
        date_col = input$map_date_col,
        site_col = if (identical(input$map_layout, "wide_month")) input$map_wm_site_col else input$map_site_col,
        count_col = input$map_count_col,
        mon_col = input$map_mon_col,
        effort_col = input$map_effort_col,
        wide_site_cols = input$map_wide_site_cols,
        wide_month_cols = input$map_wide_month_cols
      )
    } else NULL
    parse_flexible_monitoring_csv(df, zero_mode = input$zero_handling_mode %||% "na", mapping = mapping, standardize_effort = isTRUE(input$standardize_by_effort))
  })
  
  output$data_health_card <- renderUI({
    if (identical(user_state$data_mode, "upload") && is.null(input$uploaded_file)) {
      return(div(class = "ux-note", "Upload your nesting spreadsheet on the left, or switch to Synthetic example to explore."))
    }
    raw_df <- tryCatch(raw_ingested_data(), error = function(e) e)
    if (inherits(raw_df, "error")) {
      return(div(class = "alert alert-danger", conditionMessage(raw_df)))
    }
    prob <- ux_data_problem()
    if (!is.null(prob)) {
      return(div(class = "alert alert-warning", prob))
    }
    d <- processed_data()
    n_sites <- length(unique(d$Site))
    n_seasons <- length(unique(d$Season))
    yr_min <- min(d$Season, na.rm = TRUE)
    yr_max <- max(d$Season, na.rm = TRUE)
    is_monthly <- any(!is.na(d$Month))
    n_obs <- sum(d$Monitored & !is.na(d$Count) & d$Count > 0, na.rm = TRUE)
    n_gaps <- sum(!d$Monitored | is.na(d$Count), na.rm = TRUE)
    pct_gap <- if (nrow(d) > 0) round(100 * n_gaps / nrow(d)) else 0
    
    # Check consecutive unmonitored seasons
    all_yrs <- seq(yr_min, yr_max)
    obs_yr <- vapply(all_yrs, function(y) any(d$Season == y & d$Monitored & !is.na(d$Count) & d$Count > 0), logical(1))
    r_gap <- rle(!obs_yr)
    max_yr_gap <- if (any(r_gap$values)) max(r_gap$lengths[r_gap$values]) else 0L
    tail_gap <- if (length(obs_yr) > 0 && !obs_yr[length(obs_yr)]) r_gap$lengths[length(r_gap$lengths)] else 0L
    
    # Build plain-English caveats
    caveats <- list()
    if (n_gaps > 0) {
      if (is_monthly) {
        caveats[[length(caveats) + 1]] <- sprintf(
          "%d unmonitored month(s) (%d%% of the table) will be filled in from %s seasonal nesting pattern—assuming the timing of peak nesting hasn't shifted dramatically over time.",
          n_gaps, pct_gap, if (n_sites > 1) "each beach's" else "this beach's"
        )
      } else {
        caveats[[length(caveats) + 1]] <- sprintf(
          "%d unmonitored season(s) (%d%%) will be estimated smoothly from surrounding years.",
          n_gaps, pct_gap
        )
      }
    } else {
      caveats[[length(caveats) + 1]] <- "Complete survey record with no missing periods to fill in."
    }
    if (n_seasons < 10) {
      caveats[[length(caveats) + 1]] <- "Short record (< 10 seasons): long-term trend estimates will have wide uncertainty."
    }
    if (pct_gap >= 40) {
      caveats[[length(caveats) + 1]] <- "Many missing periods (> 40%): results rely more heavily on consistent seasonal timing."
    }
    if (max_yr_gap >= 2) {
      caveats[[length(caveats) + 1]] <- sprintf("Includes a %d-year gap with no surveys—avoid over-interpreting short-term swings.", max_yr_gap)
    }
    if (tail_gap >= 2) {
      caveats[[length(caveats) + 1]] <- sprintf("Last %d seasons have no surveys—current nesting-female abundance will have wide uncertainty.", tail_gap)
    }
    eff_shift <- attr(raw_df, "effort_shift_pct") %||% NA_real_
    eff_std <- isTRUE(attr(raw_df, "effort_standardized"))
    if (is.finite(eff_shift) && abs(eff_shift) >= 25) {
      if (eff_std) {
        caveats[[length(caveats) + 1]] <- sprintf("Survey effort shifted by %+.0f%% over time; counts are standardized by effort.", eff_shift)
      } else {
        caveats[[length(caveats) + 1]] <- sprintf("Survey effort shifted by %+.0f%% over time—part of any trend may reflect detection changes. Use 'Standardize counts by effort' in Column mapping if counts scale with effort.", eff_shift)
      }
    }
    
    n_zeros <- attr(raw_df, "n_zeros_handled") %||% 0L
    if (n_zeros > 0L && identical(attr(raw_df, "zero_mode"), "na")) {
      caveats[[length(caveats) + 1]] <- sprintf("%d zero count(s) are treated as unmonitored gaps.", n_zeros)
    }
    
    tech_line <- if (isTRUE(input$tech_details)) {
      p(class = "ux-muted", style = "margin-top:6px;margin-bottom:0;",
        sprintf("Technical note: Parsed %s format (%s); %d positive observations, %d missing cells.",
                attr(raw_df, "detected_format") %||% "Long",
                if (is_monthly) "monthly" else "annual", n_obs, n_gaps))
    } else NULL
    
    alert_cls <- if (n_seasons < 10 || pct_gap >= 40 || max_yr_gap >= 2) "alert alert-warning" else "alert alert-success"
    div(
      class = alert_cls,
      tags$b(sprintf("Loaded %d %s counts from %d %s (%d–%d, %d seasons).",
                     n_obs, if (is_monthly) "monthly" else "annual", n_sites,
                     if (n_sites == 1) "beach" else "beaches", yr_min, yr_max, n_seasons)),
      tags$ul(style = "margin:6px 0 0 18px;padding:0;", lapply(caveats, tags$li)),
      tech_line
    )
  })
  
  output$sufficiency_precheck_ui <- renderUI({
    d <- tryCatch(processed_data(), error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) return(NULL)
    yr_min <- min(d$Season, na.rm = TRUE); yr_max <- max(d$Season, na.rm = TRUE)
    n_seasons <- length(unique(d$Season))
    n_gaps <- sum(!d$Monitored | is.na(d$Count), na.rm = TRUE)
    pct_gap <- if (nrow(d) > 0) round(100 * n_gaps / nrow(d)) else 0
    all_yrs <- seq(yr_min, yr_max)
    obs_yr <- vapply(all_yrs, function(y) any(d$Season == y & d$Monitored & !is.na(d$Count) & d$Count > 0), logical(1))
    r_gap <- rle(!obs_yr)
    tail_gap <- if (length(obs_yr) > 0 && !obs_yr[length(obs_yr)]) r_gap$lengths[length(r_gap$lengths)] else 0L
    flags <- character(0)
    if (n_seasons < 10) flags <- c(flags, sprintf("Short record (%d seasons; <10): trend estimates will carry wide uncertainty.", n_seasons))
    if (tail_gap >= 2) flags <- c(flags, sprintf("Missing last %d seasons: current abundance estimate will be uncertain.", tail_gap))
    if (pct_gap >= 40) flags <- c(flags, sprintf("%d%% missing cells: assumes seasonal nesting timing stayed consistent.", pct_gap))
    if (length(flags) == 0L) {
      div(class = "alert alert-success", style = "padding:8px 12px;margin-bottom:0;font-size:13px;",
          tags$b("Data sufficiency check: "), sprintf("%d seasons ready for trend and abundance estimation.", n_seasons))
    } else {
      div(class = "alert alert-warning", style = "padding:8px 12px;margin-bottom:0;font-size:13px;",
          tags$b("Data sufficiency note: "), paste(flags, collapse = " "))
    }
  })
  
  output$timeframe_ui <- renderUI({
    df <- tryCatch(raw_ingested_data(), error = function(e) NULL)
    if (is.null(df) || nrow(df) == 0) return(NULL)
    s_start <- as.integer(input$season_start_month %||% 4L)
    indexed <- add_nesting_season(df, s_start)
    yr_range <- range(indexed$Season, na.rm = TRUE)
    sliderInput("timeframe_filter", "Select nesting seasons:", min = yr_range[1], max = yr_range[2], value = yr_range, step = 1, sep = "")
  })
  
  output$period_override_ui <- renderUI({
    df <- tryCatch(raw_ingested_data(), error = function(e) NULL)
    if (is.null(df) || nrow(df) == 0 || !any(!is.na(df$Month))) return(NULL)
    all_sites <- sort(unique(df$Site))
    default_6mo <- all_sites[grepl("W_|Wermon|Wamlana|Waspait|Waenibe", all_sites, ignore.case = TRUE)]
    tagList(
      selectInput(
        "season_start_month",
        tagList("Nesting season begins in:", ux_info("Season start", "Pick the month before your main nesting peak so that a continuous nesting season isn't split across two calendar years.")),
        choices = setNames(1:12, month.name), selected = 4
      ),
      selectizeInput(
        "six_month_sites",
        tagList("Beaches with two nesting peaks/yr:", ux_info("Bimodal beaches", "Only select beaches that have two distinct nesting peaks each year (e.g., summer + winter). Leave blank for standard single-peak beaches.")),
        choices = all_sites, selected = default_6mo, multiple = TRUE
      )
    )
  })
  
  processed_data <- reactive({
    df <- tryCatch(raw_ingested_data(), error = function(e) NULL)
    if (is.null(df) || nrow(df) == 0) return(NULL)
    s_start <- as.integer(input$season_start_month %||% 4L)
    df <- add_nesting_season(df, s_start)
    if (!is.null(input$timeframe_filter)) {
      df <- df %>% filter(Season >= input$timeframe_filter[1], Season <= input$timeframe_filter[2])
    }
    df
  })
  
  ux_data_problem <- reactive({
    if (identical(user_state$data_mode, "walkthrough") && !is.null(user_state$walkthrough_df)) return(NULL)
    if (identical(user_state$data_mode, "upload") && is.null(input$uploaded_file)) return("Upload nesting data or choose Synthetic example.")
    d <- processed_data()
    if (is.null(d) || nrow(d) == 0) return("No nesting records in selected timeframe.")
    if (!any(d$Monitored & is.finite(d$Count) & d$Count > 0)) return("At least one positive monitored nest count is required.")
    if (any(d$Monitored & !is.na(d$Count) & d$Count == 0)) return("Found observed zero count(s); use blank Count and Monitored = FALSE for unmonitored periods.")
    NULL
  })
  
  ux_biology_problem <- reactive({
    p <- tryCatch(current_model_params(input), error = function(e) conditionMessage(e))
    if (is.character(p)) return(p)
    NULL
  })
  
  output$ux_progress <- renderUI({
    ids <- c("setup_data", "setup_species", "setup_goal", "results_view", "actions_view", "results")
    labels <- c("Data", "Turtle", "Question", "Results", "Actions", "Compare")
    data_ok <- is.null(ux_data_problem())
    bio_ok <- is.null(ux_biology_problem())
    fit_ok <- !is.null(vault$fit)
    comp_ok <- !is.null(vault$step5_summary)
    enabled <- c(TRUE, data_ok, data_ok && bio_ok, fit_ok, fit_ok, fit_ok && comp_ok)
    current <- input$wizard_steps %||% "setup_data"
    div(class = "ux-nav", role = "navigation",
        style = "grid-template-columns:repeat(6,minmax(0,1fr));",
        lapply(seq_along(ids), function(i) {
          tags$button(
            type = "button", disabled = if (!enabled[i]) "disabled" else NULL,
            `aria-current` = if (ids[i] == current) "step" else NULL,
            onclick = sprintf("Shiny.setInputValue('ux_nav','%s',{priority:'event'})", ids[i]),
            tags$small(sprintf("STEP %d", i)), labels[i]
          )
        }))
  })
  
  output$ux_data_status <- renderUI({
    prob <- ux_data_problem()
    if (!is.null(prob)) return(div(class = "ux-note", prob))
    d <- processed_data()
    div(class = "alert alert-success", sprintf("Data ready: %s records · %s beach(es) · seasons %s–%s.", nrow(d), length(unique(d$Site)), min(d$Season), max(d$Season)))
  })
  
  output$ux_biology_status <- renderUI({
    prob <- ux_biology_problem()
    if (!is.null(prob)) return(div(class = "ux-note", "Choose a reference profile or complete the missing values. ", prob))
    div(class = "alert alert-success", "Population biology complete.")
  })
  
  output$qaqc_alerts <- renderUI({
    df <- processed_data()
    if (is.null(df) || nrow(df) == 0) return(NULL)
    nas <- sum(!df$Monitored | is.na(df$Count))
    if (nas > 0) {
      div(class = "alert alert-warning", sprintf("QA/QC Note: %d unmonitored/missing cells will be imputed by the unified Stan Fourier state-space model.", nas))
    } else {
      div(class = "alert alert-success", "QA/QC Pass: Complete observations ready.")
    }
  })
  
  output$preview_annual_raw <- renderPlot({
    d <- processed_data(); req(d)
    d_obs <- d[d$Monitored & !is.na(d$Count), , drop = FALSE]
    monthly <- any(!is.na(d_obs$Month))
    d_obs$Time <- if (monthly) as.Date(sprintf("%04d-%02d-01", d_obs$Year, d_obs$Month)) else d_obs$Year
    n_s <- length(unique(d_obs$Site))
    n_cols <- if (n_s > 2L) 2L else 1L
    ggplot(d_obs, aes(x = Time, y = Count, color = Site)) +
      geom_line(linewidth = 0.75) + geom_point(size = 1.5) +
      facet_wrap(~Site, scales = "free_y", ncol = n_cols) +
      labs(x = if (monthly) "Date" else "Season", y = "Observed nests") +
      get_plot_theme() +
      scale_color_manual(values = rep((APP_THEME$palette), length.out = max(6L, length(unique(d_obs$Site))))) +
      theme(legend.position = "none")
  }, height = function() {
    d <- tryCatch(processed_data(), error = function(e) NULL)
    n_s <- if (is.null(d)) 1L else max(1L, length(unique(d$Site)))
    n_rows <- if (n_s > 2L) ceiling(n_s / 2L) else n_s
    max(380L, as.integer(185L * n_rows))
  }, alt = "Time-series plot of observed nest counts by beach.")
  
  output$data_preview_table_raw <- renderTable({
    d <- processed_data(); req(d); head(d, 25)
  })
  
  output$preview_monthly_seasonality <- renderPlot({
    d <- processed_data(); req(d, any(!is.na(d$Month)))
    d_obs <- d %>% filter(Monitored, !is.na(Count))
    n_s <- length(unique(d_obs$Site))
    n_cols <- if (n_s > 2L) 2L else 1L
    ggplot(d_obs, aes(x = Seq_Month, y = Count, group = factor(Season), color = factor(Season))) +
      geom_line(alpha = 0.75) + geom_point(size = 1.2) +
      scale_x_continuous(breaks = 1:12, labels = month.abb[biological_month_order(input$season_start_month %||% 4L)]) +
      facet_wrap(~Site, scales = "free_y", ncol = n_cols) +
      get_plot_theme() + theme(legend.position = "none") +
      labs(x = "Season month", y = "Observed nests")
  }, height = function() {
    d <- tryCatch(processed_data(), error = function(e) NULL)
    n_s <- if (is.null(d)) 1L else max(1L, length(unique(d$Site)))
    n_rows <- if (n_s > 2L) ceiling(n_s / 2L) else n_s
    max(360L, as.integer(185L * n_rows))
  })
  
  output$seasonality_recommendation <- renderUI({
    d <- processed_data(); req(d, any(!is.na(d$Month)))
    sites <- sort(unique(d$Site))
    recs <- lapply(sites, function(st) {
      sub <- d %>% filter(Site == st, !is.na(Month), !is.na(Count))
      if (nrow(sub) == 0) return(NULL)
      sum_act <- sum(sub$Count[sub$Month %in% 4:9], na.rm = TRUE)
      win_act <- sum(sub$Count[sub$Month %in% c(10:12, 1:3)], na.rm = TRUE)
      tot <- sum_act + win_act
      if (tot == 0) return(NULL)
      bimodal <- (win_act / tot > 0.25) && (sum_act / tot > 0.25)
      tags$li(tags$b(st, ": "), if (bimodal) "Suggested 6-Month Period (bimodal)" else "Suggested 12-Month Period (unimodal)")
    })
    tags$ul(recs)
  })
  
  # --- STEP 4: UNIFIED STAN MODEL + BAYESIAN MARSS ---
  observeEvent(input$run_model, {
    req(is.null(ux_data_problem()), is.null(ux_biology_problem()))
    d <- processed_data()
    params <- current_model_params(input)
    s_start <- as.integer(input$season_start_month %||% 4L)
    rec_ref <- recommend_reference_site_from_observations(d, s_start)
    ref_site <- if (isTRUE(input$override_reference_site) && !is.null(input$reference_site)) input$reference_site else rec_ref$reference_site
    
    tryCatch(withProgress(message = "Estimating population trend...", value = 0.15, {
      fit_obj <- run_unified_stan_fit(
        df = d, params = params, reference_site = ref_site,
        season_start_month = s_start,
        six_month_sites = input$six_month_sites %||% character(0),
        sampling_mode = if (isTRUE(input$high_precision_mode)) "reference" else "fast",
        cf_sd = external_se$cf_sd %||% 0.0
      )
      vault$fit <- fit_obj
      vault$sep_fits <- NULL
      setProgress(value = 0.70, detail = "Checking whether beaches share one trend...")
      vault$marss <- tryCatch(run_bayesian_marss_check(fit_obj, params), error = function(e) NULL)
      updateSelectInput(session, "pva_site_filter", choices = c("All Beaches (Regional Total)", fit_obj$sites), selected = "All Beaches (Regional Total)")
      nt_med_init <- median(fit_obj$draws$regional_nesters[, ncol(fit_obj$draws$regional_nesters)])
      auto_crit <- max(5L, as.integer(round(0.5 * nt_med_init)))
      updateNumericInput(session, "quasi_ext_threshold", value = auto_crit)
      g <- input$user_goal %||% "actions"
      updateRadioButtons(session, "results_goal_view", selected = if (identical(g, "trend")) "trend" else "abundance")
      setProgress(value = 1.0, detail = "Complete!")
      nav_select("wizard_steps", "results_view")
    }), error = function(e) {
      showNotification(paste("Stan fit failed:", conditionMessage(e)), type = "error", duration = NULL)
    })
  })
  
  output$ux_fit_status <- renderUI({
    req(vault$fit)
    if (identical(vault$fit$sampling_mode, "walkthrough")) {
      return(div(class = "alert alert-info",
                 tags$b("Guided Tour active: "),
                 "Preloaded 20-year declining Western Pacific leatherback example (-5.2%/yr) — explore Results, Q vs. R, Actions, and Compare with zero wait."))
    }
    max_rhat <- max(vault$fit$summary$rhat, na.rm = TRUE)
    ok <- is.finite(max_rhat) && max_rhat <= 1.05
    if (isTRUE(input$tech_details)) {
      div(class = if (ok) "alert alert-success" else "alert alert-warning",
          sprintf("Unified Stan fit complete (%s mode; max R-hat = %.3f).", vault$fit$sampling_mode, max_rhat))
    } else {
      div(class = if (ok) "alert alert-success" else "alert alert-warning",
          if (ok) "Trend estimate complete — all model checks passed." else "Trend estimate complete — consider re-running in Publication precision mode for higher accuracy.")
    }
  })
  
  output$summary_stats <- renderUI({
    req(vault$fit)
    u_draws <- vault$fit$draws$U
    reg_n <- vault$fit$draws$regional_nesters
    nt_draws <- reg_n[, ncol(reg_n)]
    r_med <- median(u_draws)
    r_lo <- quantile(u_draws, 0.025)
    r_hi <- quantile(u_draws, 0.975)
    pct_yr <- (exp(r_med) - 1) * 100
    dir_lbl <- if (pct_yr <= -0.5) "Declining" else if (pct_yr >= 0.5) "Increasing" else "Roughly stable"
    tech_part <- if (isTRUE(input$tech_details)) sprintf(" (r = %.3f, 95%% CI: %.3f to %.3f)", r_med, r_lo, r_hi) else ""
    uncertain_note <- if (r_lo < 0 && r_hi > 0) {
      p(class = "ux-muted", style = "margin-bottom:0;",
        "Note: Because the uncertainty range spans both decline and growth, the true direction is uncertain—testing management options in the next step will show how sensitive the outlook is.")
    } else NULL
    gv <- input$results_goal_view %||% "actions"
    abund_line <- if (!identical(gv, "trend")) {
      p(class = if (is.null(uncertain_note)) "ux-muted" else NULL,
        sprintf("Estimated ~%s nesting females in %d (likely range: %s–%s).",
                format(round(median(nt_draws)), big.mark = ","),
                max(vault$fit$years),
                format(round(quantile(nt_draws, 0.025)), big.mark = ","),
                format(round(quantile(nt_draws, 0.975)), big.mark = ",")))
    } else {
      p(class = "ux-muted", style = "margin-bottom:4px;", "Showing nest-count trend based on your monitoring records.")
    }
    div(
      class = "ux-panel",
      h4(sprintf("%s at %+.1f%% per year%s", dir_lbl, pct_yr, tech_part)),
      abund_line,
      uncertain_note
    )
  })
  
  output$clean_baseline_plot <- renderPlot({
    req(vault$fit)
    reg_n <- vault$fit$draws$regional_nesters
    yrs <- vault$fit$years
    df_p <- data.frame(
      Year = yrs,
      Median = apply(reg_n, 2, median),
      Lower = apply(reg_n, 2, quantile, 0.025),
      Upper = apply(reg_n, 2, quantile, 0.975)
    )
    a_cfg <- APP_THEME
    ggplot(df_p, aes(x = Year, y = Median)) +
      geom_ribbon(aes(ymin = Lower, ymax = Upper), fill = a_cfg$primary, alpha = 0.18) +
      geom_line(color = a_cfg$primary, linewidth = 1.25) +
      get_plot_theme() +
      labs(x = "Nesting season", y = "Estimated annual nesting females")
  }, alt = "Estimated annual nesting females over time with 95% credible interval.")
  
  output$uncertainty_takeaway_ui <- renderUI({
    req(vault$fit)
    r_vec <- vault$fit$draws$U
    nt_vec <- vault$fit$draws$regional_nesters[, ncol(vault$fit$draws$regional_nesters)]
    sp_vec <- vault$fit$draws$sigma_proc
    p_grow <- round(100 * mean(r_vec > 0))
    p_decl <- 100 - p_grow
    swing_pct <- round((exp(median(sp_vec)) - 1) * 100)
    nt_med <- median(nt_vec)
    nt_lo <- quantile(nt_vec, 0.025)
    nt_hi <- quantile(nt_vec, 0.975)
    div(
      class = "ux-note",
      tags$b("Plain-English takeaway: "),
      sprintf("There is a %d%% chance this population is growing and a %d%% chance it is declining. ", p_grow, p_decl),
      sprintf("Current nesting females are ~%s (95%% likely range: %s–%s). ",
              format(round(nt_med), big.mark = ","),
              format(round(nt_lo), big.mark = ","),
              format(round(nt_hi), big.mark = ",")),
      sprintf("Natural year-to-year swings average ±%d%%—%s",
              swing_pct,
              if (swing_pct >= 25) "which is large, so individual years bounce around and 30-year projections span a wide range."
              else "which is moderate, keeping year-to-year counts relatively steady.")
    )
  })
  
  observeEvent(input$open_unc_modal, {
    req(vault$fit)
    r_vec <- vault$fit$draws$U
    sp_vec <- vault$fit$draws$sigma_proc
    p_grow <- round(100 * mean(r_vec > 0))
    swing_pct <- round((exp(median(sp_vec)) - 1) * 100)
    showModal(modalDialog(
      title = "How to read uncertainty & spread",
      tags$ul(
        tags$li(tags$b("Annual growth (% / yr): "), sprintf("The dashed red line is zero (stable). %d%% of plausible estimates fall to the right of zero (growing), and %d%% fall to the left (declining). Wider bars mean less certainty.", p_grow, 100 - p_grow)),
        tags$li(tags$b("Current nesting females: "), "Shows the plausible range for how many adult females nested in the most recent season."),
        tags$li(tags$b("Year-to-year swings: "), sprintf("Natural ups and downs from ocean conditions and nesting cycles (currently ~±%d%%/yr). When swings are large, even a growing population can have low-count years.", swing_pct))
      ),
      easyClose = TRUE,
      footer = modalButton("Got it")
    ))
  })
  
  output$dev_posterior <- renderPlot({
    req(vault$fit)
    r_vec <- vault$fit$draws$U
    nt_vec <- vault$fit$draws$regional_nesters[, ncol(vault$fit$draws$regional_nesters)]
    sp_vec <- vault$fit$draws$sigma_proc
    op <- par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1)); on.exit(par(op))
    if (isTRUE(input$tech_details)) {
      hist(r_vec, breaks = 25, col = "#0044cc", border = "white", main = "r (log trend)", xlab = "r")
      hist(nt_vec, breaks = 25, col = "#0044cc", border = "white", main = "N_T (terminal nesters)", xlab = "N_T")
      hist(sp_vec, breaks = 25, col = "#0044cc", border = "white", main = "sigma_proc (process SD)", xlab = "sigma_proc")
    } else {
      pct_vec <- (exp(r_vec) - 1) * 100
      hist(pct_vec, breaks = 25, col = "#0044cc", border = "white", main = "Annual growth (% / yr)", xlab = "% change per year")
      abline(v = 0, lty = 2, lwd = 2, col = "#b30000")
      hist(nt_vec, breaks = 25, col = "#0044cc", border = "white", main = "Current nesting females", xlab = "Estimated females")
      hist(sp_vec, breaks = 25, col = "#0044cc", border = "white", main = "Year-to-year swings", xlab = "Natural variability")
    }
  })
  
  output$posterior_pairs_plot <- renderPlot({
    req(vault$fit)
    r_vec <- vault$fit$draws$U
    nt_vec <- vault$fit$draws$regional_nesters[, ncol(vault$fit$draws$regional_nesters)]
    q_vec <- vault$fit$draws$Q
    if (isTRUE(input$tech_details)) {
      pairs(data.frame(r = r_vec, N_T = nt_vec, Q = q_vec), pch = 20, col = rgb(0, 0.27, 0.8, 0.25))
    } else {
      pairs(data.frame(`Growth (%/yr)` = (exp(r_vec) - 1) * 100, `Current females` = nt_vec, `Year swings` = sqrt(q_vec)),
            pch = 20, col = rgb(0, 0.27, 0.8, 0.25))
    }
  })
  
  output$covariance_interpretation_text <- renderUI({
    req(vault$fit)
    r_vec <- vault$fit$draws$U
    nt_vec <- vault$fit$draws$regional_nesters[, ncol(vault$fit$draws$regional_nesters)]
    q_vec <- vault$fit$draws$Q
    if (isTRUE(input$tech_details)) {
      p(sprintf("Posterior correlations: cor(r, Q) = %.2f; cor(r, N_T) = %.2f; cor(N_T, Q) = %.2f.",
                cor(r_vec, q_vec), cor(r_vec, nt_vec), cor(nt_vec, q_vec)))
    } else {
      p(class = "ux-muted", "Paired simulation draws preserve the natural link between long-term growth rate, current population size, and year-to-year swings.")
    }
  })
  
  output$qr_plain_takeaway_ui <- renderUI({
    req(vault$fit)
    q_med <- median(vault$fit$draws$Q, na.rm = TRUE)
    r_mat <- vault$fit$draws$R
    r_meds <- apply(r_mat, 2, median, na.rm = TRUE)
    r_avg <- mean(r_meds, na.rm = TRUE)
    tot <- q_med + r_avg
    pct_q <- if (tot > 0) round(100 * q_med / tot) else 50
    pct_r <- 100 - pct_q
    div(
      class = "ux-note",
      tags$b(sprintf("Signal vs. Noise: ~%d%% real biological swings (Q) · ~%d%% survey/counting noise (R). ", pct_q, pct_r)),
      if (pct_r >= 60) {
        "Most of the year-to-year wobble in your raw counts is survey noise rather than true population crashes—filtering R out gives a much clearer trend."
      } else if (pct_q >= 60) {
        "Most of the wobble reflects real year-to-year biological or environmental swings (e.g., nesting cycles, ocean conditions) rather than counting error."
      } else {
        "Biological swings and survey counting noise contribute roughly equally to year-to-year count fluctuations."
      }
    )
  })
  
  output$qr_variance_plot <- renderPlot({
    req(vault$fit)
    q_med <- median(vault$fit$draws$Q, na.rm = TRUE)
    r_mat <- vault$fit$draws$R
    sites <- vault$fit$sites
    df_qr <- bind_rows(lapply(seq_along(sites), function(i) {
      r_i <- median(r_mat[, i], na.rm = TRUE)
      tot <- max(1e-9, q_med + r_i)
      data.frame(
        Site = rep(sites[i], 2),
        Component = factor(c("Biological swings (Q)", "Survey / counting noise (R)"),
                           levels = c("Survey / counting noise (R)", "Biological swings (Q)")),
        Pct = c(100 * q_med / tot, 100 * r_i / tot),
        stringsAsFactors = FALSE
      )
    }))
    ggplot(df_qr, aes(x = Site, y = Pct, fill = Component)) +
      geom_col(width = 0.55) +
      coord_flip() +
      scale_fill_manual(values = c("Biological swings (Q)" = APP_THEME$primary, "Survey / counting noise (R)" = "#8c8c8c")) +
      get_plot_theme() +
      labs(x = NULL, y = "Share of year-to-year count variance (%)", fill = NULL)
  })
  
  output$qr_summary_table <- renderTable({
    req(vault$fit)
    q_vec <- vault$fit$draws$Q
    sp_vec <- vault$fit$draws$sigma_proc
    r_mat <- vault$fit$draws$R
    sites <- vault$fit$sites
    rows <- list(data.frame(
      Component = "Biological swings (Q = sigma_proc^2)",
      Scope = "Regional",
      `SD` = sprintf("%.3f", median(sp_vec, na.rm = TRUE)),
      `Variance` = sprintf("%.4f", median(q_vec, na.rm = TRUE)),
      check.names = FALSE
    ))
    for (i in seq_along(sites)) {
      r_i <- r_mat[, i]
      rows[[length(rows) + 1L]] <- data.frame(
        Component = "Survey noise (R = sigma_y^2)",
        Scope = sites[i],
        `SD` = sprintf("%.3f", median(sqrt(r_i), na.rm = TRUE)),
        `Variance` = sprintf("%.4f", median(r_i, na.rm = TRUE)),
        check.names = FALSE
      )
    }
    bind_rows(rows)
  }, striped = TRUE, rownames = FALSE)
  
  observeEvent(input$open_diag_modal, {
    showModal(modalDialog(
      title = "Understanding model reliability & Q vs. R",
      tags$ul(
        tags$li(tags$b("Chain Agreement (R-hat <= 1.05): "), "The model runs multiple independent searches from different starting points. R-hat near 1.00 means every run landed on the same answer."),
        tags$li(tags$b("Geweke Z-score (|Z| < 1.96): "), "Compares the first 10% of the run against the last 50%. A score within +/-1.96 confirms the sampler did not drift and reached steady state."),
        tags$li(tags$b("Effective Sample Size (ESS): "), "Counts how many truly independent future draws we obtained after accounting for autocorrelation (higher is more precise; >= 100 is solid, >= 400 is publication-grade)."),
        tags$li(tags$b("Divergent transitions: "), "Should be 0. Divergences warn that the sampler struggled with a steep corner of the model."),
        tags$li(tags$b("Q vs. R (Signal vs. Noise): "), "Q measures real year-to-year biological swings; R measures beach-counting noise. Separating them prevents mistaking missed patrols or count noise for a population crash.")
      ),
      easyClose = TRUE,
      footer = modalButton("Got it")
    ))
  })
  
  output$dev_diagnostics <- renderTable({
    req(vault$fit)
    s <- vault$fit$summary
    keep <- s[grepl("^(r|sigma_proc|sigma_y|terminal_nesters|a_free)", s$variable), , drop = FALSE]
    if (nrow(keep) == 0L) keep <- head(s, 20)
    plain_nm <- vapply(keep$variable, function(v) {
      if (v == "r") "Long-term growth rate (r)"
      else if (v == "sigma_proc") "Biological swing SD (Q = sigma_proc^2)"
      else if (grepl("^sigma_y", v)) paste("Survey noise SD (R)", sub("^sigma_y", "", v))
      else if (v == "terminal_nesters") "Current nesting females (N_T)"
      else if (grepl("^a_free", v)) paste("Beach offset", sub("^a_free", "", v))
      else v
    }, character(1))
    data.frame(
      Parameter = plain_nm,
      Median = round(keep$median, 4),
      `95% CI` = sprintf("%.3f to %.3f", keep$q5, keep$q95),
      `R-hat` = round(keep$rhat, 3),
      `Bulk ESS` = round(keep$ess_bulk, 0),
      `Geweke Z` = if ("geweke_z" %in% names(keep)) round(keep$geweke_z, 2) else NA_real_,
      check.names = FALSE
    )
  }, striped = TRUE, rownames = FALSE)
  
  output$dev_download_diagnostics <- downloadHandler(
    filename = "stan_diagnostics.csv",
    content = function(file) write.csv(vault$fit$summary, file, row.names = FALSE)
  )
  
  output$marss_loo_recommendation_ui <- renderUI({
    req(vault$marss)
    m <- vault$marss
    if (identical(m$status, "BYPASSED_SINGLE_SITE")) {
      return(div(class = "alert alert-info", tags$b("Single beach: "), "Only one beach is selected, so a regional comparison is not needed."))
    }
    show_tech <- isTRUE(input$tech_details)
    plain_headline <- if (m$trend_heterogeneity_flag) {
      "Beaches appear to follow different trends — consider analyzing diverging beaches separately."
    } else if (m$process_asynchrony_flag) {
      "Beaches share a similar long-term trend, though year-to-year ups and downs differ slightly."
    } else {
      "One regional trend makes sense — these beaches move together well enough to combine."
    }
    plain_body <- sprintf(
      "Across %d beaches, the chance of a meaningful difference (>2%%/yr) between the fastest and slowest beach is %.0f%% (typical gap: %.1f%%/yr).",
      m$n_sites, 100 * m$prob_max_trend_diff_gt_tol, 100 * m$max_trend_diff_median
    )
    tech_badge <- if (show_tech) {
      div(
        style = "background:#fff;border:1px solid #ced4da;border-radius:6px;padding:8px;margin-top:8px;",
        tags$b("ΔELPD_LOO (Separate − Pooled): "), sprintf("%.2f ± %.2f SE", m$delta_elpd_loo, m$se_delta_elpd),
        tags$br(),
        tags$b("P(max |r_j − r_k| > 0.02): "), sprintf("%.1f%% (median max diff = %.3f yr⁻¹)", 100 * m$prob_max_trend_diff_gt_tol, m$max_trend_diff_median)
      )
    } else NULL
    div(
      class = if (m$trend_heterogeneity_flag) "alert alert-warning" else "alert alert-success",
      tags$b("Regional trend check: "), plain_headline,
      p(style = "margin:4px 0 0 0;", plain_body),
      tech_badge
    )
  })
  
  output$convergence_plain_summary <- renderUI({
    req(vault$fit)
    s <- vault$fit$summary
    max_rhat <- max(s$rhat, na.rm = TRUE)
    min_ess <- min(s$ess_bulk, na.rm = TRUE)
    gz <- if ("geweke_z" %in% names(s)) s$geweke_z else NA_real_
    max_gz <- if (any(is.finite(gz))) max(abs(gz), na.rm = TRUE) else NA_real_
    n_div <- vault$fit$hmc_diag$num_divergent %||% NA_integer_
    
    rhat_ok <- is.finite(max_rhat) && max_rhat <= 1.05
    ess_ok <- is.finite(min_ess) && min_ess >= 100
    gz_ok <- is.na(max_gz) || max_gz <= 1.96
    div_ok <- is.na(n_div) || n_div == 0L
    
    div(
      class = "ux-kpi-strip",
      style = "grid-template-columns:repeat(4,minmax(0,1fr));margin-bottom:12px;",
      div(
        class = "ux-kpi-box",
        div(class = "ux-kpi-label", "Chain agreement (R-hat)"),
        div(class = "ux-kpi-val", sprintf("%s · %.3f", if (rhat_ok) "Pass" else "Check", max_rhat)),
        div(class = "ux-kpi-sub", "Target <= 1.05")
      ),
      div(
        class = "ux-kpi-box",
        div(class = "ux-kpi-label", "Geweke stationarity"),
        div(class = "ux-kpi-val", if (is.finite(max_gz)) sprintf("%s · |Z|=%.2f", if (gz_ok) "Pass" else "Check", max_gz) else "N/A"),
        div(class = "ux-kpi-sub", "Target |Z| < 1.96")
      ),
      div(
        class = "ux-kpi-box",
        div(class = "ux-kpi-label", "Effective samples (ESS)"),
        div(class = "ux-kpi-val", sprintf("%s · %.0f", if (ess_ok) "Pass" else "Low", min_ess)),
        div(class = "ux-kpi-sub", "Target >= 100 (400+ ideal)")
      ),
      div(
        class = "ux-kpi-box",
        div(class = "ux-kpi-label", "Sampler divergences"),
        div(class = "ux-kpi-val", if (is.na(n_div)) "N/A" else sprintf("%s · %d", if (div_ok) "Pass" else "Check", n_div)),
        div(class = "ux-kpi-sub", "Target 0 divergences")
      )
    )
  })
  
  output$table_u <- renderTable({
    req(vault$fit)
    rows <- list(data.frame(Model = "Unified Pooled (Stan)", Site = "Regional", r_median = sprintf("%.4f", median(vault$fit$draws$U)), stringsAsFactors = FALSE))
    if (!is.null(vault$marss) && identical(vault$marss$status, "EVALUATED")) {
      for (i in seq_along(vault$fit$sites)) {
        rows[[length(rows) + 1]] <- data.frame(
          Model = "MARSS Independent (Stan)", Site = vault$fit$sites[i],
          r_median = sprintf("%.4f", vault$marss$r_site_medians[i]), stringsAsFactors = FALSE
        )
      }
    }
    bind_rows(rows)
  })
  
  output$unified_trend_plot <- renderPlot({
    req(vault$fit)
    yrs <- vault$fit$years
    eta <- vault$fit$draws$X
    a <- vault$fit$draws$A %||% matrix(0, nrow = nrow(eta), ncol = 1L)
    n_cols <- if (length(vault$fit$sites) > 2L) 2L else 1L
    dfs <- lapply(seq_along(vault$fit$sites), function(i) {
      pred <- exp(sweep(eta, 1L, a[, i], "+"))
      data.frame(
        Year = yrs, Site = vault$fit$sites[i],
        Median = apply(pred, 2, median),
        Lower = apply(pred, 2, quantile, 0.025),
        Upper = apply(pred, 2, quantile, 0.975)
      )
    })
    a_cfg <- APP_THEME
    ggplot(bind_rows(dfs), aes(x = Year, y = Median)) +
      geom_ribbon(aes(ymin = Lower, ymax = Upper), fill = a_cfg$accent, alpha = 0.18) +
      geom_line(color = a_cfg$accent, linewidth = 1.05) +
      facet_wrap(~Site, scales = "free_y", ncol = n_cols) +
      get_plot_theme() +
      labs(x = "Season", y = "Estimated annual nesters")
  }, height = function() {
    n_s <- if (is.null(vault$fit)) 1L else max(1L, length(vault$fit$sites))
    n_rows <- if (n_s > 2L) ceiling(n_s / 2L) else n_s
    max(380L, as.integer(185L * n_rows))
  })
  
  output$reference_site_ui <- renderUI({
    d <- processed_data(); req(d)
    rec <- recommend_reference_site_from_observations(d, as.integer(input$season_start_month %||% 4L))
    div(class = "alert alert-info", sprintf("Reference beach (a_1 = 0): %s (%s)", rec$reference_site, rec$selection_reason))
  })
  
  # --- STEP 5: SCENARIOS & EXTENSIONS 1–3 ---
  observeEvent(input$apply_builder_schedule, {
    yrs <- seq(input$builder_start_year, input$builder_end_year)
    t_cnt <- ifelse(yrs < input$builder_reduction_year, input$builder_baseline_take, input$builder_reduced_take)
    ux$loaded_threat <- data.frame(year = yrs, turtles = t_cnt, median_cm = input$builder_mean_cm, mortality = input$builder_mortality)
    showNotification("Guided threat schedule applied.", type = "message")
  })
  
  observeEvent(input$threat_csv, {
    req(input$threat_csv)
    ux$loaded_threat <- read.csv(input$threat_csv$datapath, stringsAsFactors = FALSE)
    showNotification("Threat CSV loaded.", type = "message")
  })
  
  observeEvent(input$action_csv, {
    req(input$action_csv)
    ux$loaded_action <- read.csv(input$action_csv$datapath, stringsAsFactors = FALSE)
    showNotification("Action CSV loaded.", type = "message")
  })
  
  output$ux_scenario_review <- renderUI({
    m <- input$pva_mode %||% ""
    if (!nzchar(m)) return(NULL)
    desc <- if (m == "mode_threat") {
      if (identical(input$threat_input_type, "static")) {
        sprintf("Threat: %g interactions/yr at %g cm (%.0f%% mortality).",
                input$threat_interactions %||% 0, input$threat_mean_len %||% 0, 100 * (input$threat_mort_score %||% 0))
      } else {
        "Threat: custom multi-year schedule."
      }
    } else if (m == "mode_action") {
      act <- input$action_type %||% ""
      if (!nzchar(act)) return(NULL)
      sprintf("Conservation: %s.", act)
    } else {
      acts <- input$portfolio_active %||% character(0)
      if (length(acts) == 0) return(NULL)
      paste("Combined:", paste(acts, collapse = " + "))
    }
    div(class = "ux-note", sprintf("%s Forecast: %d yrs; proportional scaling %s%s.",
                                   desc,
                                   as.integer(input$pva_years %||% 30L),
                                   if (isTRUE(input$take_density_dependent)) "ON" else "OFF",
                                   if ((input$carrying_capacity %||% 0) > 0) sprintf("; ceiling K = %g", input$carrying_capacity) else ""))
  })
  
  mgmt_targets_reactive <- reactive({
    req(vault$fit)
    params <- tryCatch(current_model_params(input), error = function(e) NULL)
    if (is.null(params)) return(NULL)
    sel_site <- input$pva_site_filter %||% "All Beaches (Regional Total)"
    if (sel_site == "All Beaches (Regional Total)") {
      nt_med <- median(vault$fit$draws$regional_nesters[, ncol(vault$fit$draws$regional_nesters)])
    } else {
      s_idx <- match(sel_site, vault$fit$sites)
      a_col <- if (!is.null(vault$fit$draws$A)) vault$fit$draws$A[, s_idx] else rep(0, nrow(vault$fit$draws$X))
      nt_med <- median(exp(vault$fit$draws$X[, ncol(vault$fit$draws$X)] + a_col))
    }
    r_med <- median(vault$fit$draws$U)
    pct_yr <- (exp(r_med) - 1) * 100
    
    # Per-unit ANE equivalents over 50-year horizon
    ane_nest_1 <- sum(conservation_ane_schedule(
      "nests", rep(1, 50), params,
      eggs = input$override_eggs %||% 77.9,
      hatch = input$action_protected_hatch %||% 1.0,
      emergence = input$action_protected_emergence %||% 0.70,
      year1 = input$override_syr1 %||% 0.0625,
      emergence_basis = input$action_emergence_basis %||% "conditional_on_hatching",
      counterfactual_emergence_per_egg = input$action_counterfactual_emergence %||% 0.60
    )) / 50
    # More accurate: cumulative ANE of 1 unit added once (sum of kernel)
    len1 <- max(1e-3, params$linf * (1 - exp(-params$k * (1 - params$t0))))
    eggs <- input$override_eggs %||% 77.9
    prot_em <- if (identical(input$action_emergence_basis %||% "conditional_on_hatching", "conditional_on_hatching")) {
      (input$action_protected_hatch %||% 1.0) * (input$action_protected_emergence %||% 0.70)
    } else (input$action_protected_emergence %||% 0.70)
    d_em <- max(0.01, prot_em - (input$action_counterfactual_emergence %||% 0.60))
    ane_per_nest <- eggs * d_em * (input$override_syr1 %||% 0.0625) * sum(fishery_ane_kernel(len1, 1.0, params, 50))
    ane_per_yr1 <- sum(fishery_ane_kernel(len1, 1.0, params, 50))
    ane_per_adult <- sum(fishery_ane_kernel(params$mat_p * params$linf, 1.0, params, 50))
    
    if (r_med < 0) {
      target_ane <- nt_med * (1 - exp(r_med))
      list(
        declining = TRUE, pct_yr = pct_yr, nt_med = nt_med, target_ane = target_ane,
        ane_per_nest = ane_per_nest, ane_per_yr1 = ane_per_yr1, ane_per_adult = ane_per_adult,
        nests_needed = max(1L, ceiling(target_ane / max(1e-6, ane_per_nest))),
        yr1_needed = max(1L, ceiling(target_ane / max(1e-6, ane_per_yr1))),
        adults_needed = max(1L, ceiling(target_ane / max(1e-6, ane_per_adult)))
      )
    } else {
      budget_ane <- nt_med * (exp(r_med) - 1)
      list(
        declining = FALSE, pct_yr = pct_yr, nt_med = nt_med, budget_ane = budget_ane,
        ane_per_nest = ane_per_nest, ane_per_yr1 = ane_per_yr1, ane_per_adult = ane_per_adult,
        adults_budget = floor(budget_ane / max(1e-6, ane_per_adult))
      )
    }
  })
  
  output$step5_briefing_card <- renderUI({
    tgt <- mgmt_targets_reactive()
    d <- processed_data()
    if (is.null(tgt) || is.null(d)) return(NULL)
    
    n_sites <- length(unique(d$Site))
    yr_min <- min(d$Season, na.rm = TRUE)
    yr_max <- max(d$Season, na.rm = TRUE)
    n_gaps <- sum(!d$Monitored | is.na(d$Count), na.rm = TRUE)
    is_monthly <- any(!is.na(d$Month))
    
    dir_lbl <- if (tgt$pct_yr <= -0.5) "Declining" else if (tgt$pct_yr >= 0.5) "Increasing" else "Stable"
    beach_sub <- if (n_sites > 1 && !is.null(vault$marss) && identical(vault$marss$status, "EVALUATED")) {
      if (isTRUE(vault$marss$trend_heterogeneity_flag)) sprintf("Beaches differ (%s)", input$pva_site_filter %||% "All Beaches")
      else "Beaches move together"
    } else "Single beach"
    
    pkey <- input$parameter_preset %||% "custom"
    preset_lbl <- if (pkey %in% names(SPECIES_PRESET_LIBRARY)) SPECIES_PRESET_LIBRARY[[pkey]]$short_label else "Custom biology"
    
    ane_tip <- ux_info(
      "What is a nesting-female equivalent?",
      "One nesting-female equivalent (ANE) equals the annual nesting contribution of 1 adult female, putting nests, yearlings, and adults on the same scale."
    )
    
    if (tgt$declining) {
      impl_ui <- tagList(
        h4(style = "margin-top:0;margin-bottom:6px;",
           tags$b(sprintf("Management implications: need ~%.1f annual nesting-female units", tgt$target_ane)),
           ane_tip, tags$b("/yr to stop decline")),
        tags$ul(
          style = "margin-bottom: 12px;",
          tags$li(tags$b(sprintf("Protect ~%s nests/yr", format(tgt$nests_needed, big.mark = ","))), " — slowest to show up (15–25+ yr lag)"),
          tags$li(tags$b(sprintf("Release ~%s headstarted yearlings/yr", format(tgt$yr1_needed, big.mark = ","))), " — medium lag (10–20 yrs)"),
          tags$li(tags$b(sprintf("Save ~%s adult females/yr", format(tgt$adults_needed, big.mark = ","))), " — fastest to show up (3–5 yr lag)")
        ),
        div(
          class = "ux-actions", style = "margin:0;",
          actionButton("quick_test_all3", "Compare all 3 actions →", class = "btn-primary"),
          actionButton("quick_test_nests", sprintf("Test %s nests/yr", format(tgt$nests_needed, big.mark = ",")), class = "btn-outline-primary"),
          actionButton("quick_test_yr1", sprintf("Test %s headstarted/yr", format(tgt$yr1_needed, big.mark = ",")), class = "btn-outline-primary"),
          actionButton("quick_test_adults", sprintf("Test %s adults/yr", format(tgt$adults_needed, big.mark = ",")), class = "btn-outline-primary")
        )
      )
    } else {
      impl_ui <- tagList(
        h4(style = "margin-top:0;margin-bottom:6px;",
           tags$b(sprintf("Management implications: ~%.1f annual nesting-female units", tgt$budget_ane)),
           ane_tip, tags$b(sprintf("/yr buffer (~%d adults/yr)", max(0L, tgt$adults_budget)))),
        p(class = "ux-muted", style = "margin-bottom: 12px;",
          "Upper break-even threshold before growth turns negative (assumes nothing changes; not a safe harvest target)."),
        div(
          class = "ux-actions", style = "margin:0;",
          actionButton("open_play_mixer", "Test extra conservation ↓", class = "btn-primary"),
          actionButton("open_play_threat", "Test an uncertain threat ↓", class = "btn-outline-primary")
        )
      )
    }
    
    tagList(
      div(
        class = "ux-kpi-strip",
        div(
          class = "ux-kpi-box",
          div(class = "ux-kpi-label", "1. Uploaded"),
          div(class = "ux-kpi-val", sprintf("%s %s (%d–%d)", format(nrow(d), big.mark = ","), if (is_monthly) "monthly" else "annual", yr_min, yr_max)),
          div(class = "ux-kpi-sub", sprintf("%d beach%s%s", n_sites, if (n_sites == 1) "" else "es",
                                            if (n_gaps > 0) sprintf(" · %d gaps filled", n_gaps) else ""))
        ),
        div(
          class = "ux-kpi-box",
          div(class = "ux-kpi-label", "2. What we learned"),
          div(class = "ux-kpi-val", sprintf("%s %+.1f%%/yr · ~%s females", dir_lbl, tgt$pct_yr, format(round(tgt$nt_med), big.mark = ","))),
          div(class = "ux-kpi-sub", beach_sub)
        ),
        div(
          class = "ux-kpi-box",
          div(class = "ux-kpi-label", "3. Key assumptions"),
          div(class = "ux-kpi-val", "Assumes nothing changes"),
          div(
            class = "ux-kpi-sub",
            sprintf("%s · ", preset_lbl),
            actionButton("open_brief_modal", "Read full details", class = "btn-link", style = "padding:0;font-size:12px;")
          )
        )
      ),
      div(class = "ux-card-target", impl_ui)
    )
  })
  
  observeEvent(input$open_brief_modal, {
    tgt <- mgmt_targets_reactive(); req(tgt)
    showModal(modalDialog(
      title = "Assumptions & why stabilization takes time",
      tags$ul(
        tags$li(tags$b("Nothing changes: "), "Baseline projections assume ocean conditions, survival rates, existing threats, and current protections stay at recent historical levels."),
        tags$li(tags$b("Missing surveys: "), "Unmonitored months or years are filled using your beach's seasonal nesting pattern, assuming peak nesting timing hasn't shifted dramatically."),
        tags$li(tags$b("Why nests & yearlings take decades: "), "Protected eggs do not appear on the nesting beach until turtles survive and mature (often 15–25+ years)."),
        tags$li(tags$b("Why adult protection works gradually: "), "Females nest only every few years, so saving 1 adult adds a fraction of a nest each year.")
      ),
      easyClose = TRUE,
      footer = modalButton("Got it")
    ))
  })
  
  output$step5_saved_bar <- renderUI({
    if (length(ux$scenarios) == 0L) return(NULL)
    div(
      class = "ux-panel",
      div(
        style = "display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;",
        tags$b(sprintf("Saved options (%d) — Status Quo is always included", length(ux$scenarios))),
        actionButton("ux_go_results", "Compare selected →", class = "btn-primary btn-sm")
      ),
      div(lapply(names(ux$scenarios), function(id) {
        s <- ux$scenarios[[id]]
        div(
          style = "display:flex;justify-content:space-between;align-items:center;padding:5px 0;border-top:1px solid #d9e2ec;",
          span(tags$b(s$name)),
          div(
            style = "display:flex;gap:6px;",
            tags$button(type = "button", class = "btn btn-sm btn-outline-secondary",
                        onclick = sprintf("Shiny.setInputValue('ux_edit_id', '%s', {priority: 'event'})", id), "Edit"),
            tags$button(type = "button", class = "btn btn-sm btn-outline-danger",
                        onclick = sprintf("Shiny.setInputValue('ux_delete_id', '%s', {priority: 'event'})", id), "×")
          )
        )
      }))
    )
  })
  
  add_action_scenario_and_compare <- function(act_type, amt, label_str) {
    req(vault$fit)
    id <- paste0("scen_", ux$next_id)
    ux$next_id <- ux$next_id + 1L
    snap <- reactiveValuesToList(input)
    snap$pva_mode <- "mode_action"
    snap$action_type <- act_type
    snap$action_input_type <- "static"
    if (act_type == "A: Protect Nests") snap$action_static_nests <- amt
    if (act_type == "B: Headstarting") snap$action_static_head <- amt
    if (act_type == "C: Stop Adult Poaching") snap$action_static_adults <- amt
    ux$scenarios[[id]] <- list(id = id, name = label_str, values = snap)
    id
  }
  
  run_and_show_compare <- function(selected_ids) {
    choices <- setNames(names(ux$scenarios), vapply(ux$scenarios, `[[`, character(1), "name"))
    updateCheckboxGroupInput(session, "ux_compare_ids", choices = choices, selected = selected_ids)
    updateSelectInput(session, "sens_scenario_id", choices = choices, selected = selected_ids[1])
    nav_select("wizard_steps", "results")
    run_comparison_engine(selected_ids)
  }
  
  observeEvent(input$quick_test_all3, {
    tgt <- mgmt_targets_reactive(); req(tgt, tgt$declining)
    id1 <- add_action_scenario_and_compare("A: Protect Nests", tgt$nests_needed, sprintf("Protect %s nests/yr", format(tgt$nests_needed, big.mark = ",")))
    id2 <- add_action_scenario_and_compare("B: Headstarting", tgt$yr1_needed, sprintf("Release %s yearlings/yr", format(tgt$yr1_needed, big.mark = ",")))
    id3 <- add_action_scenario_and_compare("C: Stop Adult Poaching", tgt$adults_needed, sprintf("Save %s adults/yr", format(tgt$adults_needed, big.mark = ",")))
    run_and_show_compare(c(id1, id2, id3))
  })
  
  observeEvent(input$quick_test_nests, {
    tgt <- mgmt_targets_reactive(); req(tgt, tgt$declining)
    id <- add_action_scenario_and_compare("A: Protect Nests", tgt$nests_needed, sprintf("Protect %s nests/yr", format(tgt$nests_needed, big.mark = ",")))
    run_and_show_compare(id)
  })
  
  observeEvent(input$quick_test_yr1, {
    tgt <- mgmt_targets_reactive(); req(tgt, tgt$declining)
    id <- add_action_scenario_and_compare("B: Headstarting", tgt$yr1_needed, sprintf("Release %s yearlings/yr", format(tgt$yr1_needed, big.mark = ",")))
    run_and_show_compare(id)
  })
  
  observeEvent(input$quick_test_adults, {
    tgt <- mgmt_targets_reactive(); req(tgt, tgt$declining)
    id <- add_action_scenario_and_compare("C: Stop Adult Poaching", tgt$adults_needed, sprintf("Save %s adults/yr", format(tgt$adults_needed, big.mark = ",")))
    run_and_show_compare(id)
  })
  
  observeEvent(input$open_play_threat, {
    nav_select("wizard_steps", "actions_view")
    updateRadioButtons(session, "step5_pathway", selected = "uncertain_threat")
    session$sendCustomMessage("open_details_id", "step5_play_drawer")
  })
  
  observeEvent(input$open_play_mixer, {
    nav_select("wizard_steps", "actions_view")
    updateRadioButtons(session, "step5_pathway", selected = "goal_mixer")
    session$sendCustomMessage("open_details_id", "step5_play_drawer")
  })
  
  # --- PATHWAY 1: HIT A RECOVERY TARGET (MIX & MATCH) ---
  output$goal_mixer_sliders_ui <- renderUI({
    tgt <- mgmt_targets_reactive()
    if (is.null(tgt)) return(p(class = "ux-muted", "Estimate your trend in Step 4 first to unlock target sliders."))
    ref_ane <- if (tgt$declining) max(1, tgt$target_ane) else max(2, tgt$nt_med * 0.02)
    max_nests <- max(100L, as.integer(ceiling(1.5 * ref_ane / max(1e-6, tgt$ane_per_nest))))
    max_yr1   <- max(50L,  as.integer(ceiling(1.5 * ref_ane / max(1e-6, tgt$ane_per_yr1))))
    max_ad    <- max(10L,  as.integer(ceiling(1.5 * ref_ane / max(1e-6, tgt$ane_per_adult))))
    tagList(
      sliderInput("mix_nests",  "Nests protected per year",         min = 0, max = max_nests, value = 0, step = max(1L, round(max_nests / 50))),
      sliderInput("mix_yr1",    "Net-additional yearlings / year",  min = 0, max = max_yr1,   value = 0, step = max(1L, round(max_yr1 / 50))),
      sliderInput("mix_adults", "Adult female deaths averted / yr", min = 0, max = max_ad,    value = 0, step = 1)
    )
  })
  
  output$goal_mixer_progress_ui <- renderUI({
    tgt <- mgmt_targets_reactive()
    if (is.null(tgt)) return(NULL)
    n_val <- as.numeric(input$mix_nests %||% 0)
    y_val <- as.numeric(input$mix_yr1 %||% 0)
    a_val <- as.numeric(input$mix_adults %||% 0)
    total_ane <- n_val * tgt$ane_per_nest + y_val * tgt$ane_per_yr1 + a_val * tgt$ane_per_adult
    if (tgt$declining) {
      pct_cov <- min(200, round(100 * total_ane / max(1e-6, tgt$target_ane)))
      bar_w <- min(100, pct_cov)
      status_msg <- if (pct_cov >= 100) {
        sprintf("Reaches %d%% of your stabilization target (%.1f of %.1f nesting-female equivalents/yr).", pct_cov, total_ane, tgt$target_ane)
      } else {
        rem_ane <- max(0, tgt$target_ane - total_ane)
        sprintf("Covers %d%% of your stabilization target (%.1f of %.1f/yr). Short by ~%.1f/yr (about %d more nests or %d adult deaths prevented).",
                pct_cov, total_ane, tgt$target_ane, rem_ane,
                ceiling(rem_ane / max(1e-6, tgt$ane_per_nest)),
                ceiling(rem_ane / max(1e-6, tgt$ane_per_adult)))
      }
      div(
        class = "ux-note",
        div(style = "background:#e5e7eb;border-radius:6px;height:12px;width:100%;margin-bottom:8px;overflow:hidden;",
            div(style = sprintf("background:#0044cc;height:100%%;width:%d%%;transition:width 0.2s;", bar_w))),
        tags$b(status_msg)
      )
    } else {
      div(
        class = "ux-note",
        tags$b(sprintf("This conservation mix adds ~%.1f nesting-female equivalents/yr on top of your existing %+.1f%%/yr growth.", total_ane, tgt$pct_yr))
      )
    }
  })
  
  observeEvent(input$reset_goal_mix, {
    updateSliderInput(session, "mix_nests", value = 0)
    updateSliderInput(session, "mix_yr1", value = 0)
    updateSliderInput(session, "mix_adults", value = 0)
  })
  
  observeEvent(input$save_goal_mix, {
    req(vault$fit)
    n_val <- as.numeric(input$mix_nests %||% 0)
    y_val <- as.numeric(input$mix_yr1 %||% 0)
    a_val <- as.numeric(input$mix_adults %||% 0)
    act <- character(0)
    parts <- character(0)
    if (n_val > 0) { act <- c(act, "A: Protect Nests"); parts <- c(parts, sprintf("%g nests/yr", n_val)) }
    if (y_val > 0) { act <- c(act, "B: Headstart Yearlings"); parts <- c(parts, sprintf("%g yr1/yr", y_val)) }
    if (a_val > 0) { act <- c(act, "C: Stop Adult Poaching"); parts <- c(parts, sprintf("%g adults/yr", a_val)) }
    if (length(act) == 0L) {
      showNotification("Move at least one slider above 0 before testing.", type = "warning")
      return()
    }
    nm <- paste("Mix:", paste(parts, collapse = " + "))
    id <- paste0("scen_", ux$next_id)
    ux$next_id <- ux$next_id + 1L
    snap <- reactiveValuesToList(input)
    snap$pva_mode <- "mode_portfolio"
    snap$portfolio_active <- act
    snap$portfolio_nests <- n_val
    snap$portfolio_head <- y_val
    snap$portfolio_adults <- a_val
    snap$portfolio_eggs <- input$override_eggs %||% 77.9
    snap$portfolio_emergence_basis <- input$action_emergence_basis %||% "conditional_on_hatching"
    snap$portfolio_protected_hatch <- input$action_protected_hatch %||% 1.0
    snap$portfolio_protected_emergence <- input$action_protected_emergence %||% 0.70
    snap$portfolio_counterfactual_emergence <- input$action_counterfactual_emergence %||% 0.60
    snap$portfolio_year1 <- input$override_syr1 %||% 0.0625
    snap$portfolio_release_age <- input$action_release_age %||% 1
    ux$scenarios[[id]] <- list(id = id, name = nm, values = snap)
    
    choices <- setNames(names(ux$scenarios), vapply(ux$scenarios, `[[`, character(1), "name"))
    updateCheckboxGroupInput(session, "ux_compare_ids", choices = choices, selected = names(ux$scenarios))
    updateSelectInput(session, "sens_scenario_id", choices = choices, selected = id)
    nav_select("wizard_steps", "results")
    run_comparison_engine(names(ux$scenarios))
  })
  
  # --- PATHWAY 2: EXPLORE AN UNCERTAIN THREAT ---
  output$unc_threat_preview <- renderUI({
    lo <- as.numeric(input$unc_low %||% 0)
    hi <- as.numeric(input$unc_high %||% 0)
    mid <- round((lo + hi) / 2, 1)
    mort <- as.numeric(input$unc_mort %||% 0.5)
    tr <- switch(input$unc_trend %||% "steady",
                 steady = "steady each year",
                 worsening = "gradually worsening (+50% over 15 yrs)",
                 improving = "phasing down (-50% over 15 yrs)")
    div(class = "ux-note",
        sprintf("Will generate 3 scenarios (%g, %g, and %g turtles/yr at %.0f%% mortality, %s) and open Compare.",
                min(lo, hi), mid, max(lo, hi), 100 * mort, tr))
  })
  
  observeEvent(input$generate_unc_fan, {
    req(vault$fit)
    lo <- min(as.numeric(input$unc_low %||% 5), as.numeric(input$unc_high %||% 30))
    hi <- max(as.numeric(input$unc_low %||% 5), as.numeric(input$unc_high %||% 30))
    mid <- (lo + hi) / 2
    mort <- as.numeric(input$unc_mort %||% 0.50)
    params <- current_model_params(input)
    len_cm <- round(as.numeric(input$unc_stage %||% 0.65) * params$linf, 1)
    horizon <- as.integer(input$pva_years %||% 30L)
    start_yr <- max(vault$fit$years)
    yrs <- start_yr + seq_len(horizon)
    mult <- switch(input$unc_trend %||% "steady",
                   steady = rep(1.0, horizon),
                   worsening = 1.0 + 0.5 * pmin(1.0, (seq_len(horizon) - 1) / 15),
                   improving = 1.0 - 0.5 * pmin(1.0, (seq_len(horizon) - 1) / 15)
    )
    levels <- list(
      list(tag = "Optimistic", cnt = lo),
      list(tag = "Midpoint",   cnt = mid),
      list(tag = "Worst-case", cnt = hi)
    )
    for (lv in levels) {
      id <- paste0("scen_", ux$next_id)
      ux$next_id <- ux$next_id + 1L
      snap <- reactiveValuesToList(input)
      snap$pva_mode <- "mode_threat"
      snap$threat_input_type <- "table"
      snap$loaded_threat <- data.frame(
        year = yrs,
        turtles = round(lv$cnt * mult, 2),
        median_cm = len_cm,
        mortality = mort,
        stringsAsFactors = FALSE
      )
      nm <- sprintf("Threat (%s: %g/yr @ %.0fcm)", lv$tag, lv$cnt, len_cm)
      ux$scenarios[[id]] <- list(id = id, name = nm, values = snap)
    }
    choices <- setNames(names(ux$scenarios), vapply(ux$scenarios, `[[`, character(1), "name"))
    updateCheckboxGroupInput(session, "ux_compare_ids", choices = choices, selected = names(ux$scenarios))
    updateSelectInput(session, "sens_scenario_id", choices = choices, selected = names(ux$scenarios)[length(ux$scenarios)])
    nav_select("wizard_steps", "results")
    run_comparison_engine(names(ux$scenarios))
  })
  
  output$step5_marss_site_banner <- renderUI({
    req(vault$marss)
    if (!identical(vault$marss$status, "EVALUATED") || !isTRUE(vault$marss$trend_heterogeneity_flag)) return(NULL)
    div(
      class = "alert alert-warning",
      tags$b("Diverging beach trends detected: "),
      "Your beaches appear to be changing at different rates. You can evaluate a single beach or the regional total here: ",
      selectInput("pva_site_filter_banner", NULL, choices = c("All Beaches (Regional Total)", vault$fit$sites), selected = input$pva_site_filter %||% "All Beaches (Regional Total)", width = "320px")
    )
  })
  
  observeEvent(input$pva_site_filter_banner, {
    if (!identical(input$pva_site_filter_banner, input$pva_site_filter)) {
      updateSelectInput(session, "pva_site_filter", selected = input$pva_site_filter_banner)
    }
  }, ignoreInit = TRUE)
  
  auto_scenario_name <- reactive({
    m <- input$pva_mode %||% ""
    if (!nzchar(m)) return("")
    if (m == "mode_threat") {
      if (identical(input$threat_input_type %||% "static", "static")) {
        return(sprintf("Threat: %g/yr @ %gcm (D=%.0f%%)",
                       input$threat_interactions %||% 0, input$threat_mean_len %||% 0, 100 * (input$threat_mort_score %||% 0)))
      }
      return("Threat: custom schedule")
    }
    if (m == "mode_action") {
      act <- input$action_type %||% ""
      if (!nzchar(act)) return("")
      if (identical(input$action_input_type %||% "static", "table")) return(paste(act, "(CSV)"))
      return(switch(act,
                    "A: Protect Nests" = sprintf("Protect %g nests/yr", input$action_static_nests %||% 0),
                    "B: Headstarting" = sprintf("Headstart %g yearlings/yr", input$action_static_head %||% 0),
                    "C: Stop Adult Poaching" = sprintf("Avert %g adult deaths/yr", input$action_static_adults %||% 0),
                    act
      ))
    }
    acts <- input$portfolio_active %||% character(0)
    if (length(acts) == 0) return("")
    parts <- character(0)
    if ("Threat: Bycatch / Mortality" %in% acts) parts <- c(parts, sprintf("%g/yr threat", input$portfolio_threat_interactions %||% 0))
    if ("A: Protect Nests" %in% acts) parts <- c(parts, sprintf("%g nests/yr", input$portfolio_nests %||% 0))
    if ("B: Headstart Yearlings" %in% acts) parts <- c(parts, sprintf("%g headstart/yr", input$portfolio_head %||% 0))
    if ("C: Stop Adult Poaching" %in% acts) parts <- c(parts, sprintf("%g adults/yr", input$portfolio_adults %||% 0))
    paste(parts, collapse = " + ")
  })
  
  observe({
    an <- auto_scenario_name()
    cur <- trimws(input$ux_scenario_name %||% "")
    if (nzchar(an) && (!nzchar(cur) || identical(cur, ux$last_auto_name))) {
      ux$last_auto_name <- an
      updateTextInput(session, "ux_scenario_name", value = an)
    }
  })
  
  observeEvent(input$ux_save_scenario, {
    req(input$pva_mode)
    if (identical(input$pva_mode, "mode_action") && !nzchar(input$action_type %||% "")) {
      output$ux_editor_status <- renderUI(div(class = "alert alert-warning", "Please choose a conservation action in Step B first."))
      return()
    }
    if (identical(input$pva_mode, "mode_portfolio") && length(input$portfolio_active %||% character(0)) == 0L) {
      output$ux_editor_status <- renderUI(div(class = "alert alert-warning", "Please check at least one piece to combine in Step B first."))
      return()
    }
    nm <- trimws(input$ux_scenario_name)
    if (!nzchar(nm)) nm <- auto_scenario_name()
    if (!nzchar(nm)) nm <- paste("Option", ux$next_id)
    id <- if (!is.null(ux$editing_id) && ux$editing_id %in% names(ux$scenarios)) ux$editing_id else {
      new_id <- paste0("scen_", ux$next_id)
      ux$next_id <- ux$next_id + 1L
      new_id
    }
    snap <- reactiveValuesToList(input)
    snap$loaded_threat <- ux$loaded_threat
    snap$loaded_action <- ux$loaded_action
    ux$scenarios[[id]] <- list(id = id, name = nm, values = snap)
    ux$editing_id <- NULL
    updateActionButton(session, "ux_save_scenario", label = "Save option")
    
    choices <- setNames(names(ux$scenarios), vapply(ux$scenarios, `[[`, character(1), "name"))
    updateCheckboxGroupInput(session, "ux_compare_ids", choices = choices, selected = names(ux$scenarios))
    updateSelectInput(session, "sens_scenario_id", choices = choices, selected = id)
    output$ux_editor_status <- renderUI(div(class = "alert alert-success", sprintf("Saved '%s'. You can start another option or click Continue: compare.", nm)))
  })
  
  observeEvent(input$ux_edit_id, {
    id <- input$ux_edit_id
    sc <- ux$scenarios[[id]]
    req(sc)
    v <- sc$values
    ux$editing_id <- id
    updateRadioButtons(session, "step5_pathway", selected = "exact_builder")
    session$sendCustomMessage("open_details_id", "step5_play_drawer")
    ux$last_auto_name <- sc$name
    updateRadioButtons(session, "pva_mode", selected = v$pva_mode)
    updateTextInput(session, "ux_scenario_name", value = sc$name)
    if (identical(v$pva_mode, "mode_threat")) {
      updateRadioButtons(session, "threat_input_type", selected = v$threat_input_type %||% "static")
      updateNumericInput(session, "threat_interactions", value = v$threat_interactions)
      updateNumericInput(session, "threat_mean_len", value = v$threat_mean_len)
      updateNumericInput(session, "threat_mort_score", value = v$threat_mort_score)
    } else if (identical(v$pva_mode, "mode_action")) {
      updateSelectInput(session, "action_type", selected = v$action_type)
      updateRadioButtons(session, "action_input_type", selected = v$action_input_type %||% "static")
      updateNumericInput(session, "action_static_nests", value = v$action_static_nests)
      updateNumericInput(session, "action_static_head", value = v$action_static_head)
      updateNumericInput(session, "action_static_adults", value = v$action_static_adults)
    } else if (identical(v$pva_mode, "mode_portfolio")) {
      updateCheckboxGroupInput(session, "portfolio_active", selected = v$portfolio_active)
      updateNumericInput(session, "portfolio_nests", value = v$portfolio_nests)
      updateNumericInput(session, "portfolio_head", value = v$portfolio_head)
      updateNumericInput(session, "portfolio_adults", value = v$portfolio_adults)
      updateNumericInput(session, "portfolio_threat_interactions", value = v$portfolio_threat_interactions)
      updateNumericInput(session, "portfolio_threat_mean_len", value = v$portfolio_threat_mean_len)
      updateNumericInput(session, "portfolio_threat_mortality", value = v$portfolio_threat_mortality)
    }
    updateActionButton(session, "ux_save_scenario", label = "Update option")
    output$ux_editor_status <- renderUI(div(class = "alert alert-info", sprintf("Editing '%s'. Tweak your numbers and click Update option.", sc$name)))
  })
  
  observeEvent(input$ux_delete_id, {
    id <- input$ux_delete_id
    ux$scenarios[[id]] <- NULL
    if (identical(ux$editing_id, id)) {
      ux$editing_id <- NULL
      updateActionButton(session, "ux_save_scenario", label = "Save option")
    }
    choices <- if (length(ux$scenarios) > 0) setNames(names(ux$scenarios), vapply(ux$scenarios, `[[`, character(1), "name")) else character(0)
    updateCheckboxGroupInput(session, "ux_compare_ids", choices = choices, selected = names(ux$scenarios))
    updateSelectInput(session, "sens_scenario_id", choices = choices, selected = if (length(choices) > 0) choices[1] else "")
  })
  
  observeEvent(input$ux_new_scenario, {
    ux$editing_id <- NULL
    ux$last_auto_name <- ""
    updateActionButton(session, "ux_save_scenario", label = "Save option")
    updateTextInput(session, "ux_scenario_name", value = "")
    updateRadioButtons(session, "pva_mode", selected = character(0))
    updateSelectInput(session, "action_type", selected = "")
    updateCheckboxGroupInput(session, "portfolio_active", selected = character(0))
    output$ux_editor_status <- renderUI(NULL)
  })
  
  # --- COMPARE: MASTER SIMULATION ENGINE ---
  run_comparison_engine <- function(override_selected = NULL) {
    req(vault$fit)
    selected <- override_selected %||% (input$ux_compare_ids %||% character(0))
    n_sims <- as.integer(input$pva_sims %||% 250L)
    horizon <- as.integer(input$pva_years %||% 30L)
    params <- current_model_params(input)
    
    reg_n <- vault$fit$draws$regional_nesters
    u_vec <- vault$fit$draws$U
    q_vec <- vault$fit$draws$Q
    draw_idx <- sample(seq_along(u_vec), size = n_sims, replace = TRUE)
    
    sel_site <- input$pva_site_filter %||% "All Beaches (Regional Total)"
    if (sel_site == "All Beaches (Regional Total)") {
      start_abund <- reg_n[draw_idx, ncol(reg_n)]
    } else {
      s_idx <- match(sel_site, vault$fit$sites)
      a_col <- if (!is.null(vault$fit$draws$A)) vault$fit$draws$A[draw_idx, s_idx] else rep(0, n_sims)
      start_abund <- exp(vault$fit$draws$X[draw_idx, ncol(vault$fit$draws$X)] + a_col)
    }
    U_draws <- u_vec[draw_idx]
    Q_draws <- q_vec[draw_idx]
    
    start_yr <- max(vault$fit$years)
    transition_years <- start_yr + seq_len(horizon)
    zero_eff <- rep(0, horizon)
    track_effects <- list("Current path" = list(loss = zero_eff, gain = zero_eff))
    
    for (id in selected) {
      sc <- ux$scenarios[[id]]
      v <- sc$values
      loss <- zero_eff; gain <- zero_eff
      
      if (v$pva_mode == "mode_threat") {
        if (v$threat_input_type == "static") {
          loss <- siders_fishery_ane_simulations(
            rep(v$threat_interactions, horizon), v$threat_mean_len, v$threat_mort_score,
            params, n_sims, interaction_count_mode = v$siders_count_mode %||% "fixed",
            log_length_sd = v$siders_log_length_sd %||% 0,
            logit_mortality_sd = v$siders_logit_mortality_sd %||% 0,
            ri_sd = v$siders_ri_sd %||% 0, pj_sd = v$siders_pj_sd %||% 0,
            pa_sd = v$siders_pa_sd %||% 0, pf_sd = v$siders_pf_sd %||% 0,
            force_all_interactions_fatal = isTRUE(v$siders_force_all_fatal)
          )
        } else if (!is.null(v$loaded_threat)) {
          t_al <- validate_threat_schedule(v$loaded_threat, transition_years)
          loss <- siders_fishery_ane_simulations(t_al$turtles, t_al$median_cm, t_al$mortality, params, n_sims)
        }
      } else if (v$pva_mode == "mode_action") {
        tp <- switch(v$action_type, "A: Protect Nests" = "nests", "B: Headstarting" = "yearlings", "adults")
        amt <- if (v$action_input_type == "static") {
          rep(switch(tp, nests = v$action_static_nests, yearlings = v$action_static_head, v$action_static_adults), horizon)
        } else if (!is.null(v$loaded_action)) {
          align_annual_schedule(v$loaded_action$Year, v$loaded_action$Amount, transition_years)
        } else zero_eff
        gain <- conservation_ane_schedule(
          type = tp, amount = amt, params = params,
          eggs = v$override_eggs %||% 77.9, hatch = v$action_protected_hatch %||% 1.0,
          emergence = v$action_protected_emergence %||% 0.70, year1 = v$override_syr1 %||% 0.0625,
          release_age = v$action_release_age %||% 1,
          emergence_basis = v$action_emergence_basis %||% "conditional_on_hatching",
          counterfactual_emergence_per_egg = v$action_counterfactual_emergence %||% 0.60
        )
      } else if (v$pva_mode == "mode_portfolio") {
        act <- v$portfolio_active %||% character(0)
        if ("A: Protect Nests" %in% act) {
          gain <- gain + conservation_ane_schedule(
            "nests", rep(v$portfolio_nests, horizon), params,
            eggs = v$portfolio_eggs, hatch = v$portfolio_protected_hatch,
            emergence = v$portfolio_protected_emergence, year1 = v$portfolio_year1,
            emergence_basis = v$portfolio_emergence_basis,
            counterfactual_emergence_per_egg = v$portfolio_counterfactual_emergence
          )
        }
        if ("B: Headstart Yearlings" %in% act) {
          gain <- gain + conservation_ane_schedule("yearlings", rep(v$portfolio_head, horizon), params, release_age = v$portfolio_release_age)
        }
        if ("C: Stop Adult Poaching" %in% act) {
          gain <- gain + conservation_ane_schedule("adults", rep(v$portfolio_adults, horizon), params)
        }
        if ("Threat: Bycatch / Mortality" %in% act) {
          loss <- siders_fishery_ane_simulations(
            rep(v$portfolio_threat_interactions, horizon), v$portfolio_threat_mean_len,
            v$portfolio_threat_mortality, params, n_sims
          )
        }
      }
      track_effects[[sc$name]] <- list(loss = loss, gain = gain)
    }
    
    dd_flag <- isTRUE(input$take_density_dependent)
    K_cap <- as.numeric(input$carrying_capacity %||% 0)
    clim_mode <- input$climate_stress_mode %||% "none"
    clim_r_pen <- switch(clim_mode, moderate = -0.0025, severe = -0.0050, 0.0)
    clim_em_drop <- switch(clim_mode, moderate = 0.15, severe = 0.30, 0.0)
    N_mats <- lapply(names(track_effects), function(x) {
      m <- matrix(NA_real_, nrow = n_sims, ncol = horizon + 1L)
      m[, 1L] <- start_abund
      m
    })
    names(N_mats) <- names(track_effects)
    
    for (t in seq_len(horizon)) {
      z_env <- rnorm(n_sims)
      for (scen in names(track_effects)) {
        lo <- track_effects[[scen]]$loss
        ga <- track_effects[[scen]]$gain
        l_t <- if (is.matrix(lo)) lo[, t] else rep(lo[t], n_sims)
        g_t <- (if (is.matrix(ga)) ga[, t] else rep(ga[t], n_sims)) * (1.0 - clim_em_drop * min(1.0, t / 30.0))
        N_mats[[scen]][, t + 1L] <- project_population_step(
          abundance = N_mats[[scen]][, t], start_abundance = start_abund,
          loss = l_t, gain = g_t, U = U_draws + clim_r_pen, Q = Q_draws,
          standard_normal = z_env, take_density_dependent = dd_flag, carrying_capacity = K_cap
        )
      }
    }
    
    proj_years <- start_yr + (0:horizon)
    plot_data <- bind_rows(lapply(names(N_mats), function(scen) {
      data.frame(Year = rep(proj_years, each = n_sims), SimID = rep(seq_len(n_sims), times = length(proj_years)), N = as.vector(N_mats[[scen]]), Scenario = scen)
    }))
    vault$step5_raw <- plot_data
    vault$step5_summary <- plot_data %>%
      group_by(Year, Scenario) %>%
      summarise(
        Median = median(N, na.rm = TRUE),
        Q25 = quantile(N, 0.25, na.rm = TRUE),
        Q75 = quantile(N, 0.75, na.rm = TRUE),
        Lower = quantile(N, 0.025, na.rm = TRUE),
        Upper = quantile(N, 0.975, na.rm = TRUE),
        .groups = "drop"
      )
  }
  
  observeEvent(input$open_compare_modal, {
    req(vault$step5_summary, vault$step5_raw)
    d <- vault$step5_summary; raw <- vault$step5_raw
    last_yr <- max(d$Year); first_yr <- min(d$Year)
    end_rows <- d[d$Year == last_yr, ]
    best_row <- end_rows[which.max(end_rows$Median), ]
    sq_row <- end_rows[end_rows$Scenario == "Current path", ]
    n_crit <- as.numeric(input$quasi_ext_threshold %||% 20)
    showModal(modalDialog(
      title = "How to interpret your comparison",
      tags$ul(
        tags$li(tags$b("Top-performing option: "), sprintf("'%s' ends highest at ~%s annual nesters (vs. ~%s on your current path).",
                                                           best_row$Scenario,
                                                           format(round(best_row$Median, 1), big.mark = ","),
                                                           format(round(sq_row$Median, 1), big.mark = ","))),
        tags$li(tags$b("Why intervals can look huge: "), "When year-to-year swings are large and no upper habitat cap is set, a small fraction of simulated futures compound rapidly over 30 years. Focus on the solid median line and 'Chance stable or growing', or switch the band to '50% likely range'."),
        tags$li(tags$b("Critical low risk: "), sprintf("Tracks the %% of simulated futures that dip below %g nesting females at any point during the forecast.", n_crit))
      ),
      easyClose = TRUE,
      footer = modalButton("Got it")
    ))
  })
  
  observeEvent(input$ux_run_comparison, { run_comparison_engine() })
  observeEvent(input$ux_go_results, {
    nav_select("wizard_steps", "results")
    if (!is.null(vault$fit)) run_comparison_engine()
  })
  
  output$step5_dynamic_plot <- renderPlot({
    req(vault$step5_summary, vault$fit)
    a_cfg <- APP_THEME
    pal <- rep(a_cfg$palette, length.out = max(6L, length(unique(vault$step5_summary$Scenario))))
    bm <- input$proj_band_mode %||% "95"
    
    # Historical trajectory for continuous past-to-future timeline
    sel_site <- input$pva_site_filter %||% "All Beaches (Regional Total)"
    if (sel_site == "All Beaches (Regional Total)") {
      hist_mat <- vault$fit$draws$regional_nesters
    } else {
      s_idx <- match(sel_site, vault$fit$sites)
      a_col <- if (!is.null(vault$fit$draws$A)) vault$fit$draws$A[, s_idx] else rep(0, nrow(vault$fit$draws$X))
      hist_mat <- exp(sweep(vault$fit$draws$X, 1, a_col, "+"))
    }
    hist_df <- data.frame(
      Year = vault$fit$years,
      Median = apply(hist_mat, 2, median),
      Lower = apply(hist_mat, 2, quantile, 0.025),
      Upper = apply(hist_mat, 2, quantile, 0.975),
      Q25 = apply(hist_mat, 2, quantile, 0.25),
      Q75 = apply(hist_mat, 2, quantile, 0.75)
    )
    split_yr <- max(vault$fit$years)
    
    p <- ggplot()
    if (identical(bm, "95")) {
      p <- p +
        geom_ribbon(data = hist_df, aes(x = Year, ymin = Lower, ymax = Upper), fill = "#6b7280", alpha = 0.16) +
        geom_ribbon(data = vault$step5_summary, aes(x = Year, ymin = Lower, ymax = Upper, fill = Scenario), alpha = 0.14, show.legend = FALSE)
    } else if (identical(bm, "50") && "Q25" %in% names(vault$step5_summary)) {
      p <- p +
        geom_ribbon(data = hist_df, aes(x = Year, ymin = Q25, ymax = Q75), fill = "#6b7280", alpha = 0.20) +
        geom_ribbon(data = vault$step5_summary, aes(x = Year, ymin = Q25, ymax = Q75, fill = Scenario), alpha = 0.18, show.legend = FALSE)
    }
    p +
      geom_line(data = hist_df, aes(x = Year, y = Median), color = "#111827", linewidth = 1.15) +
      geom_vline(xintercept = split_yr, linetype = "dashed", color = "#4b5563", linewidth = 0.7) +
      geom_line(data = vault$step5_summary, aes(x = Year, y = Median, color = Scenario, linetype = Scenario), linewidth = 1.2) +
      scale_color_manual(values = pal) + scale_fill_manual(values = pal) +
      get_plot_theme() +
      labs(x = "Year (dashed line = end of historical records)", y = "Annual nesting females")
  }, alt = "Continuous timeline showing historical nesting females followed by projected futures across management options.")
  
  output$ux_comparison_table <- renderTable({
    req(vault$step5_summary, vault$step5_raw)
    d <- vault$step5_summary; raw <- vault$step5_raw
    last_yr <- max(d$Year); first_yr <- min(d$Year)
    sq_end <- d$Median[d$Year == last_yr & d$Scenario == "Current path"]
    n_crit <- as.numeric(input$quasi_ext_threshold %||% 20)
    thresh_50 <- 0.5 * median(raw$N[raw$Year == first_yr & raw$Scenario == "Current path"])
    
    rows <- lapply(c("Current path", setdiff(unique(d$Scenario), "Current path")), function(sc) {
      end_r <- d[d$Year == last_yr & d$Scenario == sc, ]
      r_sc <- raw[raw$Scenario == sc, ]
      hit_50 <- tapply(r_sc$N <= thresh_50, r_sc$SimID, any)
      hit_qext <- tapply(r_sc$N < n_crit, r_sc$SimID, any)
      n_start_sim <- r_sc$N[r_sc$Year == first_yr]
      n_end_sim <- r_sc$N[r_sc$Year == last_yr]
      prob_grow <- 100 * mean(n_end_sim >= n_start_sim, na.rm = TRUE)
      c_nest <- as.numeric(input$cost_per_nest %||% 0)
      c_yr1  <- as.numeric(input$cost_per_yr1 %||% 0)
      c_ad   <- as.numeric(input$cost_per_adult %||% 0)
      has_cost <- is.finite(c_nest + c_yr1 + c_ad) && (c_nest + c_yr1 + c_ad > 0)
      ann_cost <- 0
      if (has_cost && sc != "Current path") {
        sc_obj <- NULL
        for (sid in names(ux$scenarios)) if (identical(ux$scenarios[[sid]]$name, sc)) sc_obj <- ux$scenarios[[sid]]
        if (!is.null(sc_obj)) {
          vv <- sc_obj$values
          if (identical(vv$pva_mode, "mode_action") && identical(vv$action_input_type %||% "static", "static")) {
            if (identical(vv$action_type, "A: Protect Nests")) ann_cost <- (vv$action_static_nests %||% 0) * c_nest
            if (identical(vv$action_type, "B: Headstarting")) ann_cost <- (vv$action_static_head %||% 0) * c_yr1
            if (identical(vv$action_type, "C: Stop Adult Poaching")) ann_cost <- (vv$action_static_adults %||% 0) * c_ad
          } else if (identical(vv$pva_mode, "mode_portfolio")) {
            acts <- vv$portfolio_active %||% character(0)
            if ("A: Protect Nests" %in% acts) ann_cost <- ann_cost + (vv$portfolio_nests %||% 0) * c_nest
            if ("B: Headstart Yearlings" %in% acts) ann_cost <- ann_cost + (vv$portfolio_head %||% 0) * c_yr1
            if ("C: Stop Adult Poaching" %in% acts) ann_cost <- ann_cost + (vv$portfolio_adults %||% 0) * c_ad
          }
        }
      }
      df_row <- data.frame(
        Scenario = sc,
        `Final annual nesters` = round(end_r$Median, 1),
        `95% interval` = sprintf("%.1f–%.1f", end_r$Lower, end_r$Upper),
        `Change vs current path` = round(end_r$Median - sq_end, 1),
        `Chance stable or growing` = sprintf("%.1f%%", prob_grow),
        `Chance of halving` = sprintf("%.1f%%", 100 * mean(hit_50)),
        `Critical low risk` = sprintf("%.1f%% (<%g)", 100 * mean(hit_qext), n_crit),
        check.names = FALSE
      )
      if (has_cost) {
        gain_f <- end_r$Median - sq_end
        df_row$`Annual cost` <- if (ann_cost > 0) paste0("$", format(round(ann_cost), big.mark = ",")) else "$0"
        df_row$`Cost / female gained` <- if (ann_cost > 0 && gain_f > 0.1) paste0("$", format(round(ann_cost / gain_f), big.mark = ",")) else "—"
      }
      df_row
    })
    bind_rows(rows)
  }, striped = TRUE, rownames = FALSE)
  
  output$download_projection_plot <- downloadHandler(
    filename = "Projection_Comparison.png",
    content = function(file) {
      p <- ggplot(vault$step5_summary, aes(x = Year, y = Median, color = Scenario, fill = Scenario)) +
        geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.14, color = NA) +
        geom_line(linewidth = 1.1) + theme_classic() + labs(x = "Year", y = "Projected annual nesting females")
      ggsave(file, plot = p, width = 9, height = 5, dpi = 300, bg = "white")
    }
  )
  
  output$download_projection_summary <- downloadHandler(
    filename = "Projection_Summary.csv",
    content = function(file) write.csv(vault$step5_summary, file, row.names = FALSE)
  )
  
  # --- GUIDED SENSITIVITY TESTING (TORNADO & MANAGEMENT) ---
  eval_scenario_deterministic <- function(sc, params_use, dd_flag, K_cap, horizon, eff_mult = 1.0) {
    v <- sc$values
    zero_eff <- rep(0, horizon)
    loss <- zero_eff; gain <- zero_eff
    if (v$pva_mode == "mode_threat") {
      if (v$threat_input_type == "static") {
        loss <- as.numeric(siders_fishery_ane_simulations(
          rep(v$threat_interactions * eff_mult, horizon), v$threat_mean_len, v$threat_mort_score,
          params_use, 1L
        )[1L, ])
      } else if (!is.null(v$loaded_threat)) {
        t_al <- validate_threat_schedule(v$loaded_threat, max(vault$fit$years) + seq_len(horizon))
        loss <- as.numeric(siders_fishery_ane_simulations(t_al$turtles * eff_mult, t_al$median_cm, t_al$mortality, params_use, 1L)[1L, ])
      }
    } else if (v$pva_mode == "mode_action") {
      tp <- switch(v$action_type, "A: Protect Nests" = "nests", "B: Headstarting" = "yearlings", "adults")
      amt <- if (v$action_input_type == "static") {
        rep(switch(tp, nests = v$action_static_nests, yearlings = v$action_static_head, v$action_static_adults) * eff_mult, horizon)
      } else if (!is.null(v$loaded_action)) {
        align_annual_schedule(v$loaded_action$Year, v$loaded_action$Amount * eff_mult, max(vault$fit$years) + seq_len(horizon))
      } else zero_eff
      gain <- conservation_ane_schedule(
        type = tp, amount = amt, params = params_use,
        eggs = v$override_eggs %||% 77.9, hatch = v$action_protected_hatch %||% 1.0,
        emergence = v$action_protected_emergence %||% 0.70, year1 = v$override_syr1 %||% 0.0625,
        release_age = v$action_release_age %||% 1,
        emergence_basis = v$action_emergence_basis %||% "conditional_on_hatching",
        counterfactual_emergence_per_egg = v$action_counterfactual_emergence %||% 0.60
      )
    } else if (v$pva_mode == "mode_portfolio") {
      act <- v$portfolio_active %||% character(0)
      if ("A: Protect Nests" %in% act) {
        gain <- gain + conservation_ane_schedule(
          "nests", rep(v$portfolio_nests * eff_mult, horizon), params_use,
          eggs = v$portfolio_eggs, hatch = v$portfolio_protected_hatch,
          emergence = v$portfolio_protected_emergence, year1 = v$portfolio_year1,
          emergence_basis = v$portfolio_emergence_basis,
          counterfactual_emergence_per_egg = v$portfolio_counterfactual_emergence
        )
      }
      if ("B: Headstart Yearlings" %in% act) {
        gain <- gain + conservation_ane_schedule("yearlings", rep(v$portfolio_head * eff_mult, horizon), params_use, release_age = v$portfolio_release_age)
      }
      if ("C: Stop Adult Poaching" %in% act) {
        gain <- gain + conservation_ane_schedule("adults", rep(v$portfolio_adults * eff_mult, horizon), params_use)
      }
      if ("Threat: Bycatch / Mortality" %in% act) {
        loss <- as.numeric(siders_fishery_ane_simulations(
          rep(v$portfolio_threat_interactions * eff_mult, horizon), v$portfolio_threat_mean_len,
          v$portfolio_threat_mortality, params_use, 1L
        )[1L, ])
      }
    }
    
    reg_n <- vault$fit$draws$regional_nesters
    n0_med <- median(reg_n[, ncol(reg_n)], na.rm = TRUE)
    u_med <- median(vault$fit$draws$U, na.rm = TRUE)
    traj <- numeric(horizon + 1L)
    traj[1L] <- n0_med
    for (t in seq_len(horizon)) {
      traj[t + 1L] <- project_population_step(
        abundance = traj[t], start_abundance = n0_med,
        loss = loss[t], gain = gain[t], U = u_med, Q = 0.0,
        standard_normal = 0.0, take_density_dependent = dd_flag, carrying_capacity = K_cap
      )
    }
    traj
  }
  
  sens_tornado_res <- eventReactive(input$run_sens_tornado, {
    req(vault$fit, input$sens_scenario_id, ux$scenarios[[input$sens_scenario_id]])
    sc <- ux$scenarios[[input$sens_scenario_id]]
    pct <- as.numeric(input$sens_pct %||% 0.10)
    horizon <- as.integer(input$pva_years %||% 30L)
    dd_flag <- isTRUE(input$take_density_dependent)
    K_cap <- as.numeric(input$carrying_capacity %||% 0)
    base_p <- current_model_params(input)
    
    base_end <- tail(eval_scenario_deterministic(sc, base_p, dd_flag, K_cap, horizon), 1L)
    
    specs <- list(
      list(key = "pa", label = "Adult survival (phi_a)", min_v = 0.05, max_v = 0.995),
      list(key = "pj", label = "Juvenile survival (phi_j)", min_v = 0.05, max_v = 0.995),
      list(key = "ri", label = "Remigration interval (RI)", min_v = 1.05, max_v = 10.0),
      list(key = "cf", label = "Clutch frequency (CF)", min_v = 1.0, max_v = 15.0),
      list(key = "pf", label = "Proportion female (pf)", min_v = 0.05, max_v = 0.95),
      list(key = "lmat", label = "Maturity length (L_mat)", min_v = 20.0, max_v = base_p$linf * 0.98)
    )
    
    rows <- lapply(specs, function(sp) {
      p_lo <- base_p; p_hi <- base_p
      p_lo[[sp$key]] <- min(sp$max_v, max(sp$min_v, base_p[[sp$key]] * (1 - pct)))
      p_hi[[sp$key]] <- min(sp$max_v, max(sp$min_v, base_p[[sp$key]] * (1 + pct)))
      end_lo <- tail(eval_scenario_deterministic(sc, p_lo, dd_flag, K_cap, horizon), 1L)
      end_hi <- tail(eval_scenario_deterministic(sc, p_hi, dd_flag, K_cap, horizon), 1L)
      data.frame(
        Parameter = sp$label,
        Low = end_lo - base_end,
        High = end_hi - base_end,
        Swing = abs(end_hi - end_lo),
        stringsAsFactors = FALSE
      )
    })
    df <- bind_rows(rows) %>% arrange(Swing)
    df$Parameter <- factor(df$Parameter, levels = df$Parameter)
    list(df = df, base_end = base_end, pct = pct, name = sc$name)
  })
  
  output$sens_tornado_takeaway <- renderUI({
    res <- sens_tornado_res()
    top_row <- res$df[nrow(res$df), ]
    div(
      class = "alert alert-info",
      sprintf(
        "Most influential parameter for '%s' (±%.0f%% perturbation): %s, shifting %d-year final abundance by %.1f nesters (baseline median: %.1f).",
        res$name, 100 * res$pct, as.character(top_row$Parameter), as.integer(input$pva_years %||% 30L), top_row$Swing, res$base_end
      )
    )
  })
  
  output$sens_tornado_plot <- renderPlot({
    res <- sens_tornado_res()
    d <- res$df
    ggplot(d) +
      geom_segment(aes(x = Low, xend = High, y = Parameter, yend = Parameter), linewidth = 4.5, color = APP_THEME$primary, alpha = 0.8) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      get_plot_theme() +
      labs(
        x = sprintf("Change in %d-year final abundance (nesters vs. baseline)", as.integer(input$pva_years %||% 30L)),
        y = NULL,
        title = sprintf("Vital-rate sensitivity (±%.0f%%): %s", 100 * res$pct, res$name)
      )
  }, alt = "Tornado chart showing which biological parameter has the largest effect on projected abundance.")
  
  sens_mgmt_res <- eventReactive(input$run_sens_mgmt, {
    req(vault$fit, input$sens_scenario_id, ux$scenarios[[input$sens_scenario_id]])
    sc <- ux$scenarios[[input$sens_scenario_id]]
    horizon <- as.integer(input$pva_years %||% 30L)
    K_cap <- as.numeric(input$carrying_capacity %||% 0)
    base_p <- current_model_params(input)
    proj_yrs <- max(vault$fit$years) + (0:horizon)
    
    cases <- list(
      list(label = "DD Scaling (N_t/N_0) · 100% effort", dd = TRUE, mult = 1.0),
      list(label = "Constant Take/Give · 100% effort", dd = FALSE, mult = 1.0),
      list(label = "DD Scaling (N_t/N_0) · 50% effort", dd = TRUE, mult = 0.5),
      list(label = "DD Scaling (N_t/N_0) · 150% effort", dd = TRUE, mult = 1.5)
    )
    trajs <- bind_rows(lapply(cases, function(cs) {
      tr <- eval_scenario_deterministic(sc, base_p, cs$dd, K_cap, horizon, eff_mult = cs$mult)
      data.frame(Year = proj_yrs, Median = tr, Case = cs$label, stringsAsFactors = FALSE)
    }))
    trajs
  })
  
  output$sens_mgmt_takeaway <- renderUI({
    d <- sens_mgmt_res()
    end_yr <- max(d$Year)
    sub <- d[d$Year == end_yr, ]
    dd_100 <- sub$Median[grepl("DD Scaling.*100%", sub$Case)][1]
    const_100 <- sub$Median[grepl("Constant.*100%", sub$Case)][1]
    dd_50 <- sub$Median[grepl("50% effort", sub$Case)][1]
    dd_150 <- sub$Median[grepl("150% effort", sub$Case)][1]
    div(
      class = "ux-note", style = "margin-bottom:10px;",
      tags$b("Takeaway: "),
      sprintf("At 100%% effort, Proportional scaling ends at %.1f nesters vs. %.1f under Constant fixed numbers. Half effort (50%%) ends at %.1f, while 150%% effort reaches %.1f.",
              dd_100, const_100, dd_50, dd_150)
    )
  })
  
  output$sens_mgmt_plot <- renderPlot({
    d <- sens_mgmt_res()
    pal <- rep(APP_THEME$palette, length.out = max(4L, length(unique(d$Case))))
    ggplot(d, aes(x = Year, y = Median, color = Case, linetype = Case)) +
      geom_line(linewidth = 1.1) +
      scale_color_manual(values = pal) +
      get_plot_theme() +
      labs(x = "Year", y = "Median projected nesters", color = NULL, linetype = NULL)
  })
  
  output$sens_mgmt_table <- renderTable({
    d <- sens_mgmt_res()
    end_yr <- max(d$Year)
    d %>%
      filter(Year == end_yr) %>%
      transmute(`Assumption / Effort` = Case, `Final annual nesters` = round(Median, 1))
  }, striped = TRUE, rownames = FALSE)
  
  # --- INSTANT GUIDED WALKTHROUGH (-5%/yr PRELOADED) ---
  observeEvent(input$start_walkthrough, {
    wb <- build_walkthrough_bundle()
    user_state$walkthrough_df <- wb$df
    user_state$data_mode <- "walkthrough"
    updateSelectInput(session, "parameter_preset", selected = wb$preset)
    updateRadioButtons(session, "results_goal_view", selected = "abundance")
    vault$fit <- wb$fit
    vault$marss <- wb$marss
    vault$sep_fits <- NULL
    vault$step5_summary <- NULL
    vault$step5_raw <- NULL
    ux$scenarios <- list()
    updateSelectInput(session, "pva_site_filter", choices = c("All Beaches (Regional Total)", wb$fit$sites), selected = "All Beaches (Regional Total)")
    nt_med_init <- median(wb$fit$draws$regional_nesters[, ncol(wb$fit$draws$regional_nesters)])
    updateNumericInput(session, "quasi_ext_threshold", value = max(5L, as.integer(round(0.5 * nt_med_init))))
    nav_select("wizard_steps", "results_view")
  })
  
  # --- SAVE / LOAD SESSION (.rds) ---
  make_session_bundle <- function() {
    list(
      version = "v27",
      saved_at = Sys.time(),
      data_mode = user_state$data_mode,
      walkthrough_df = user_state$walkthrough_df,
      raw_df = tryCatch(raw_ingested_data(), error = function(e) NULL),
      parameter_preset = input$parameter_preset,
      params = tryCatch(current_model_params(input), error = function(e) NULL),
      fit = vault$fit,
      marss = vault$marss,
      scenarios = ux$scenarios,
      step5_summary = vault$step5_summary,
      step5_raw = vault$step5_raw
    )
  }
  
  output$download_session_rds <- downloadHandler(
    filename = function() sprintf("turtle_analysis_%s.rds", format(Sys.Date(), "%Y%m%d")),
    content = function(file) { req(vault$fit); saveRDS(make_session_bundle(), file) }
  )
  output$download_session_rds_cmp <- downloadHandler(
    filename = function() sprintf("turtle_analysis_%s.rds", format(Sys.Date(), "%Y%m%d")),
    content = function(file) { req(vault$fit); saveRDS(make_session_bundle(), file) }
  )
  
  observeEvent(input$load_session_rds, {
    req(input$load_session_rds)
    b <- tryCatch(readRDS(input$load_session_rds$datapath), error = function(e) e)
    if (inherits(b, "error") || !is.list(b) || is.null(b$fit)) {
      showNotification("Could not load session file — make sure it is a valid .rds saved from this toolkit.", type = "error")
      return()
    }
    if (!is.null(b$raw_df)) {
      user_state$walkthrough_df <- b$raw_df
      user_state$data_mode <- "walkthrough"
    }
    if (!is.null(b$parameter_preset)) updateSelectInput(session, "parameter_preset", selected = b$parameter_preset)
    vault$fit <- b$fit
    vault$marss <- b$marss
    ux$scenarios <- b$scenarios %||% list()
    vault$step5_summary <- b$step5_summary
    vault$step5_raw <- b$step5_raw
    updateSelectInput(session, "pva_site_filter", choices = c("All Beaches (Regional Total)", b$fit$sites), selected = "All Beaches (Regional Total)")
    showNotification("Saved session restored!", type = "message")
    nav_select("wizard_steps", if (!is.null(b$step5_summary)) "results" else "results_view")
  })
  
  # --- 1-CLICK MANAGEMENT BRIEF EXPORT (HTML) ---
  output$download_brief_html <- downloadHandler(
    filename = function() sprintf("Sea_Turtle_Management_Brief_%s.html", format(Sys.Date(), "%Y%m%d")),
    content = function(file) {
      req(vault$fit)
      u_draws <- vault$fit$draws$U
      reg_n <- vault$fit$draws$regional_nesters
      nt_draws <- reg_n[, ncol(reg_n)]
      pct_yr <- (exp(median(u_draws)) - 1) * 100
      q_med <- median(vault$fit$draws$Q, na.rm = TRUE)
      r_avg <- mean(apply(vault$fit$draws$R, 2, median, na.rm = TRUE))
      pct_q <- if ((q_med + r_avg) > 0) round(100 * q_med / (q_med + r_avg)) else 50
      s <- vault$fit$summary
      max_rhat <- max(s$rhat, na.rm = TRUE)
      min_ess <- min(s$ess_bulk, na.rm = TRUE)
      gz <- if ("geweke_z" %in% names(s)) s$geweke_z else NA_real_
      max_gz <- if (any(is.finite(gz))) max(abs(gz), na.rm = TRUE) else NA_real_
      
      pkey <- input$parameter_preset %||% "custom"
      sp_lbl <- if (pkey %in% names(SPECIES_PRESET_LIBRARY)) SPECIES_PRESET_LIBRARY[[pkey]]$label else "Custom biology"
      
      tbl_html <- ""
      if (!is.null(vault$step5_summary) && !is.null(vault$step5_raw)) {
        d <- vault$step5_summary; raw <- vault$step5_raw
        last_yr <- max(d$Year); first_yr <- min(d$Year)
        sq_end <- d$Median[d$Year == last_yr & d$Scenario == "Current path"]
        n_crit <- as.numeric(input$quasi_ext_threshold %||% 20)
        rows_tr <- vapply(c("Current path", setdiff(unique(d$Scenario), "Current path")), function(sc) {
          end_r <- d[d$Year == last_yr & d$Scenario == sc, ]
          r_sc <- raw[raw$Scenario == sc, ]
          hit_q <- tapply(r_sc$N < n_crit, r_sc$SimID, any)
          p_grow <- 100 * mean(r_sc$N[r_sc$Year == last_yr] >= r_sc$N[r_sc$Year == first_yr], na.rm = TRUE)
          sprintf("<tr><td>%s</td><td>%.1f</td><td>%.1f–%.1f</td><td>%+.1f</td><td>%.1f%%</td><td>%.1f%%</td></tr>",
                  sc, end_r$Median, end_r$Lower, end_r$Upper, end_r$Median - sq_end, p_grow, 100 * mean(hit_q))
        }, character(1))
        tbl_html <- paste0(
          "<h2>Scenario Comparison (", first_yr, "–", last_yr, ")</h2>",
          "<table><thead><tr><th>Scenario</th><th>Final Nesters</th><th>95% Interval</th><th>vs. Current Path</th><th>Chance Stable/Growing</th><th>Critical Low Risk</th></tr></thead><tbody>",
          paste(rows_tr, collapse = ""),
          "</tbody></table>"
        )
      }
      
      html <- paste0(
        "<!DOCTYPE html><html><head><meta charset='utf-8'><title>Sea Turtle Management Brief</title>",
        "<style>body{font-family:Arial,sans-serif;max-width:860px;margin:32px auto;color:#1f2937;line-height:1.5;}",
        "h1{color:#185e55;border-bottom:2px solid #185e55;padding-bottom:6px;}h2{color:#185e55;margin-top:24px;}",
        ".card{background:#f8f7f2;border:1px solid #d9dfd8;border-radius:8px;padding:14px 18px;margin:12px 0;}",
        "table{width:100%;border-collapse:collapse;margin-top:10px;}th,td{border:1px solid #d1d5db;padding:8px;text-align:left;font-size:13px;}th{background:#f3f4f6;}</style></head><body>",
        "<h1>Sea Turtle Population Management Brief</h1>",
        "<p><b>Generated:</b> ", format(Sys.time(), "%Y-%m-%d %H:%M"), " &nbsp;|&nbsp; <b>Species profile:</b> ", sp_lbl, "</p>",
        "<div class='card'><b>Trend &amp; Abundance (", min(vault$fit$years), "–", max(vault$fit$years), "):</b> ",
        sprintf("%+.1f%%/yr · ~%s nesting females in %d (95%% CI: %s–%s)",
                pct_yr, format(round(median(nt_draws)), big.mark = ","), max(vault$fit$years),
                format(round(quantile(nt_draws, 0.025)), big.mark = ","), format(round(quantile(nt_draws, 0.975)), big.mark = ",")),
        "</div>",
        "<h2>Model Reliability (State-Space Diagnostics)</h2>",
        "<ul>",
        sprintf("<li><b>Signal vs. Noise:</b> %d%% real biological swings (Q) · %d%% survey noise (R)</li>", pct_q, 100 - pct_q),
        sprintf("<li><b>Convergence:</b> Max R-hat = %.3f · Min Bulk ESS = %.0f · Max |Geweke Z| = %s</li>",
                max_rhat, min_ess, if (is.finite(max_gz)) sprintf("%.2f", max_gz) else "N/A"),
        "</ul>",
        tbl_html,
        "<p style='font-size:12px;color:#6b7280;margin-top:28px;'>Generated by Sea Turtle Population Toolkit. Print this page to PDF via your browser (Ctrl+P / Cmd+P).</p>",
        "</body></html>"
      )
      writeLines(html, file, useBytes = TRUE)
    }
  )
}

shinyApp(ui, server)
