# 🐢 Sea Turtle Population Toolkit

<p align="left">
  <img src="https://img.shields.io/badge/R-%3E%3D4.0-276DC3.svg?logo=r" alt="R version" />
  <img src="https://img.shields.io/badge/Shiny-Interactive%20App-0072B2.svg?logo=rstudio" alt="Shiny" />
  <img src="https://img.shields.io/badge/Backend-CmdStanR-CC0000.svg" alt="CmdStanR" />
  <img src="https://img.shields.io/badge/Status-Early%20Public%20Release-2E7D32.svg" alt="Status" />
</p>

**A decision-support application and reproducible Bayesian modeling pipeline for translating nesting-beach monitoring records into unified population trajectories and evaluating management scenarios for threats and conservation actions.**

Designed for conservation practitioners, managers, and researchers who need an evidence-based path from incomplete field monitoring data to population-level viability without requiring custom Bayesian MCMC coding.

Accompanying manuscript:

> Ortega, A. A., Z. A. Siders, T. Eguchi, R. N. M. Ahrens, T. T. Jones, and S. L. Martin (In review). *A common demographic currency for linking anthropogenic impacts to population status in sea turtles.* *Conservation Biology* (Conservation Methods).

---

## 🧭 The 6-Step App Workflow (`app.R`)

1. **Your data** — Upload annual or monthly nesting records (single or multiple beaches). Automatically flags short records (<10 seasons), multi-year gaps, and survey-effort shifts (with optional effort standardization), or lets you launch an **instant guided tour (`-5%/yr`)** or reload a saved `.rds` session.
2. **Your turtle** — Choose from built-in species presets (including all seven sea turtle species), estimate provisional clutch frequency or remigration interval from local data, or import bias-corrected vital rates and standard errors from external mark-recapture analyses (e.g., Program MARK / MSORD).
3. **Your question** — Tailor the analysis scope to **Trend only**, **Trend + abundance**, or the **Full management brief**.
4. **Results** — Fit the unified **CmdStanR** state-space and Fourier imputation model (with optional multi-beach MARSS trend-heterogeneity diagnostics), inspect process vs. observation variance (**`Q` vs. `R`**), and review plain-English MCMC convergence checks (**R-hat**, **Geweke Z**, **ESS**, and **divergences**).
5. **Actions** — Translate stage-specific threats (**Take**: bycatch, coastal mortality, or phased annual CSV schedules) and conservation actions (**Give**: nest protection, headstarting, adult mortality reduction) into **Annual Nester Equivalents (ANE)**, with optional climate-stress scenarios and unit costs.
6. **Compare** — Evaluate paired 30-year stochastic projections side by side with continuous historical-to-future trajectories, risk and **cost-per-female-gained** tables, biological and effort/scaling sensitivity checks, and a one-click **1-page Management Brief (HTML)** export.

---

## ⚡ Quickstart

### 1. Prerequisites
Install R (≥ 4.2), the required CRAN packages, and [CmdStan](https://mc-stan.org/cmdstanr/articles/cmdstanr.html) via `cmdstanr`:

```r
install.packages(c(
  "shiny", "bslib", "ggplot2", "dplyr", "tidyr",
  "posterior", "loo", "mvtnorm", "truncnorm"
))
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

### 2. Clone & Launch
```bash
git clone https://github.com/AnnaOrtega-NOAA/sea-turtle-population-toolkit.git
cd sea-turtle-population-toolkit
```

In R or RStudio:
```r
shiny::runApp("app.R")
```

For a zero-wait walkthrough on **Step 1**, click **`Take an instant guided tour (-5%/yr) →`**.

---

## 📁 Repository Structure

```text
sea-turtle-population-toolkit/
├── app.R                                 # Interactive 6-step Shiny decision-support app
├── README.md                             # Quickstart, structure, and reproducibility guide
├── CITATION.cff                          # Citation metadata
├── stan/
│   ├── ane_common_currency.stan          # Unified state-space, Fourier & ANE Stan model
│   └── marss_beach_heterogeneity.stan    # Multi-beach MARSS trend heterogeneity model
├── R/
│   ├── 01_run_unified_analysis.R         # Math verification, baseline, sensitivity & stress-test suite
│   └── 02_generate_figures_tables.R      # Reproduces manuscript Figures 2, 3, 4, S1 & tables
└── examples/                             # Demo CSVs for testing app.R workflows
    ├── mock_1_effort_illusion_loggerhead.csv
    ├── mock_2_diverging_beaches_leatherback.csv
    ├── mock_3_noisy_green_turtle_enso.csv
    └── mock_4_bycatch_reduction_schedule.csv
```

---

## 🧪 Reproducing Manuscript Results & Figures

Run the verification, baseline, sensitivity, and figure-generation pipeline from the repository root:

```r
Sys.setenv(SPECIES_PRESET = "leatherback", RUN_PHASE = "math_verify")
source("R/01_run_unified_analysis.R")

Sys.setenv(RUN_PHASE = "baseline")
source("R/01_run_unified_analysis.R")

Sys.setenv(RUN_PHASE = "sensitivity")
source("R/01_run_unified_analysis.R")

source("R/02_generate_figures_tables.R")
```

---

## 📚 Foundational References

* **Martin, S. L., Siders, Z., Eguchi, T., Langseth, B. J., Yau, A., Baker, J. D., Ahrens, R. N. M., & Jones, T. T. (2020a).** *Assessing the Population-level Impacts of North Pacific Loggerhead and Western Pacific Leatherback Turtle Interactions in the Hawaii-based Shallow-set Longline Fishery.* NOAA Technical Memorandum NMFS-PIFSC-95, 137 p. [doi:10.25923/ydp1-f891](https://doi.org/10.25923/ydp1-f891)
* **Martin, S. L., Siders, Z., Eguchi, T., Langseth, B., Yau, A., Baker, J., Ahrens, R., & Jones, T. T. (2020b).** *Update to Assessing the Population-level Impacts of North Pacific Loggerhead and Western Pacific Leatherback Turtle Interactions: Inclusion of the Hawaii-based Deep-set and American Samoa-based Longline Fisheries.* NOAA Technical Memorandum NMFS-PIFSC-101, 67 p. [doi:10.25923/pnf2-2q77](https://doi.org/10.25923/pnf2-2q77)
* **Siders, Z. A., Martin, S. L., Ahrens, R. N. M., & Jones, T. T. (2023).** *Update incorporating uncertainty in maturation and fishery takes into population-level impacts of western Pacific leatherback sea turtles.* PIFSC Internal Report IR-23-03, 29 p.
* **Siders, Z. A., Martin, S. L., Ahrens, R. N. M., & Jones, T. T. (2025).** *Update to NOAA Technical Memorandum NMFS-PIFSC-101: Incorporating Uncertainty in Maturation and Recent Fishery Takes into the Population-Level Impacts of Western Pacific Leatherback Sea Turtles.* NOAA Technical Memorandum TM-PIFSC-184, 43 p.
* **Ortega, A. A., Siders, Z. A., Eguchi, T., Ahrens, R. N. M., Jones, T. T., & Martin, S. L. (In review).** *A common demographic currency for linking anthropogenic impacts to population status in sea turtles.* *Conservation Biology*.

---

## 🏛️ NOAA & Department of Commerce Disclaimer

This repository is a scientific product and is not an official communication of the National Oceanic and Atmospheric Administration (NOAA), the National Marine Fisheries Service (NMFS), or the United States Department of Commerce (DOC).

The scientific results, models, and conclusions presented in this software are intended to support decision analysis and do not represent formal regulatory determinations, Endangered Species Act (ESA) biological opinions, or official agency policy.
