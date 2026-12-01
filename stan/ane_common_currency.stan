// =============================================================================
// stan/ane_common_currency.stan
// Unified Bayesian Common-Currency Model for Sea Turtle Assessment & Accounting
//
// Extensions integrated:
//   1. Balanced density-dependent Take & Give (take_density_dependent = 1)
//   2. Multi-stage Take with stage-specific mortality D_i (stage_take_per_year, stage_mort_prob)
//   3. Carrying capacity ceiling (K) & 30-year quasi-extinction indicators (N_crit)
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

  real<lower=0> adult_take_per_year;                       // Baseline adult count for 1:1 nest comparison
  vector<lower=0>[n_ref_sizes] stage_take_per_year;        // Change 2: Annual interactions per reference size class
  vector<lower=0, upper=1>[n_ref_sizes] stage_mort_prob;   // Change 2: Interaction mortality probability D_i per stage
  real<lower=0> benchmark_n0;                              // Benchmark starting abundance (default 500)
  int<lower=0, upper=1> take_density_dependent;            // Change 1: 0 = constant Take/Give, 1 = proportional to N_t / N_ref
  real<lower=0> carrying_capacity;                         // Change 3: Upper ceiling K for dynamic projections (0 = uncapped)
  real<lower=0> quasi_ext_threshold;                       // Change 3: Quasi-extinction threshold N_crit
}

parameters {
  real eta0;
  real<lower=-1.0, upper=1.0> r;
  real<lower=1e-6, upper=1.0> sigma_proc;
  vector<lower=-6.0, upper=6.0>[n_years - 1] z_proc;
  vector[n_sites > 1 ? n_sites - 1 : 0] a_free;

  // Orthogonalized monthly residual SD (sigma_tot) and process variance share (rho)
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

  // Exact marginalized Gaussian observation likelihood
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

  // Exact conditional posterior draw of latent monthly log nests X[t, k][m]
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

  // Continuous ANE-vs-SCL curve
  vector[n_scl_grid] ane_scl_curve;
  for (g in 1:n_scl_grid) {
    real len_g = fmin(scl_grid[g], mat_p * linf);
    vector[pathway_horizon + 1] pw = calc_demographic_pathway_full(
      len_g, pathway_horizon, linf, k, t0, lmat, sig_mat, mat_p,
      phi_juv, phi_adult, pf, ri
    );
    ane_scl_curve[g] = sum(pw[1:pathway_horizon]);
  }

  // Reference-size arrival waves & cumulative ANE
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

  // Nest-protection Give pathway (hatchlings -> Year 1 -> maturity)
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

  // Change 2: Multi-stage Take with stage-specific mortality D_i (Eqs. 16-17)
  // Accumulates stage-specific Take waves across projection years so immature Take
  // respects maturation delays while adult Take (index 1) applies immediately.
  vector[pathway_horizon] take_ane_wave = rep_vector(0.0, pathway_horizon);
  real take_ane_annual = 0.0;
  for (s in 1:n_ref_sizes) {
    real eff_take_s = stage_take_per_year[s] * stage_mort_prob[s];
    take_ane_annual += eff_take_s * ane_ref_totals[s];
    take_ane_wave += eff_take_s * to_vector(ane_ref_waves[s]);
  }

  // Parity quotas required to offset annual Take
  real quota_adult = take_ane_annual / ane_adult;
  real quota_subadult = take_ane_annual / ane_subadult;
  real quota_yearling = take_ane_annual / ane_yearling;
  real quota_nest = ane_nest > 0 ? (take_ane_annual / ane_nest) : 0.0;

  // 30-year forward projection vectors
  vector[proj_horizon + 1] bench_status_quo;
  vector[proj_horizon + 1] bench_take_only;
  vector[proj_horizon + 1] bench_parity_adult;
  vector[proj_horizon + 1] bench_parity_subadult;
  vector[proj_horizon + 1] bench_parity_yearling;
  vector[proj_horizon + 1] bench_parity_nest;
  vector[proj_horizon + 1] bench_one_to_one_nest;

  vector[proj_horizon + 1] dyn_status_quo;
  vector[proj_horizon + 1] dyn_take_only;
  vector[proj_horizon + 1] dyn_parity_adult;
  vector[proj_horizon + 1] dyn_parity_nest;

  // Change 3: 30-year quasi-extinction indicators (1 if N_t < quasi_ext_threshold)
  int<lower=0, upper=1> qext_dyn_sq = 0;
  int<lower=0, upper=1> qext_dyn_take = 0;
  int<lower=0, upper=1> qext_dyn_parity_adult = 0;
  int<lower=0, upper=1> qext_dyn_parity_nest = 0;

  {
    bench_status_quo[1] = benchmark_n0;
    bench_take_only[1] = benchmark_n0;
    bench_parity_adult[1] = benchmark_n0;
    bench_parity_subadult[1] = benchmark_n0;
    bench_parity_yearling[1] = benchmark_n0;
    bench_parity_nest[1] = benchmark_n0;
    bench_one_to_one_nest[1] = benchmark_n0;

    dyn_status_quo[1] = terminal_nesters;
    dyn_take_only[1] = terminal_nesters;
    dyn_parity_adult[1] = terminal_nesters;
    dyn_parity_nest[1] = terminal_nesters;

    if (terminal_nesters < quasi_ext_threshold) {
      qext_dyn_sq = 1;
      qext_dyn_take = 1;
      qext_dyn_parity_adult = 1;
      qext_dyn_parity_nest = 1;
    }

    for (t in 1:proj_horizon) {
      int max_lag_p = min(t, pathway_horizon);
      int max_lag_n = min(t, pathway_horizon + 1);
      real take_arr_t = sum(take_ane_wave[1:max_lag_p]);
      real arr_adult  = quota_adult * sum(ane_ref_waves[n_ref_sizes, 1:max_lag_p]);
      real arr_sub    = quota_subadult * sum(ane_ref_waves[3, 1:max_lag_p]);
      real arr_yr     = quota_yearling * sum(ane_ref_waves[1, 1:max_lag_p]);
      real arr_nest   = quota_nest * sum(nest_ane_wave[1:max_lag_n]);
      real arr_1to1   = adult_take_per_year * sum(nest_ane_wave[1:max_lag_n]);

      // Change 1: Scale BOTH Take and Give proportionally to N_t / N_ref when take_density_dependent == 1
      real sc_b_only = (take_density_dependent == 1) ? (bench_take_only[t]       / fmax(benchmark_n0, 1e-6)) : 1.0;
      real sc_b_ad   = (take_density_dependent == 1) ? (bench_parity_adult[t]    / fmax(benchmark_n0, 1e-6)) : 1.0;
      real sc_b_sub  = (take_density_dependent == 1) ? (bench_parity_subadult[t] / fmax(benchmark_n0, 1e-6)) : 1.0;
      real sc_b_yr   = (take_density_dependent == 1) ? (bench_parity_yearling[t] / fmax(benchmark_n0, 1e-6)) : 1.0;
      real sc_b_nst  = (take_density_dependent == 1) ? (bench_parity_nest[t]     / fmax(benchmark_n0, 1e-6)) : 1.0;
      real sc_b_1to1 = (take_density_dependent == 1) ? (bench_one_to_one_nest[t] / fmax(benchmark_n0, 1e-6)) : 1.0;

      bench_status_quo[t + 1]      = bench_status_quo[t];
      bench_take_only[t + 1]       = fmax(0.0, bench_take_only[t] - sc_b_only * take_arr_t);
      bench_parity_adult[t + 1]    = fmax(0.0, fmax(0.0, bench_parity_adult[t]    - sc_b_ad   * take_arr_t) + sc_b_ad   * arr_adult);
      bench_parity_subadult[t + 1] = fmax(0.0, fmax(0.0, bench_parity_subadult[t] - sc_b_sub  * take_arr_t) + sc_b_sub  * arr_sub);
      bench_parity_yearling[t + 1] = fmax(0.0, fmax(0.0, bench_parity_yearling[t] - sc_b_yr   * take_arr_t) + sc_b_yr   * arr_yr);
      bench_parity_nest[t + 1]     = fmax(0.0, fmax(0.0, bench_parity_nest[t]     - sc_b_nst  * take_arr_t) + sc_b_nst  * arr_nest);
      bench_one_to_one_nest[t + 1] = fmax(0.0, fmax(0.0, bench_one_to_one_nest[t] - sc_b_1to1 * take_arr_t) + sc_b_1to1 * arr_1to1);

      real z_env = normal_rng(0.0, 1.0);

      // Change 3: Logistic growth ceiling K applied when r > 0 and carrying_capacity > 0
      real r_sq  = (carrying_capacity > 0.0 && r > 0.0) ? r * fmax(0.0, 1.0 - dyn_status_quo[t]   / carrying_capacity) : r;
      real r_tk  = (carrying_capacity > 0.0 && r > 0.0) ? r * fmax(0.0, 1.0 - dyn_take_only[t]    / carrying_capacity) : r;
      real r_ad  = (carrying_capacity > 0.0 && r > 0.0) ? r * fmax(0.0, 1.0 - dyn_parity_adult[t] / carrying_capacity) : r;
      real r_nst = (carrying_capacity > 0.0 && r > 0.0) ? r * fmax(0.0, 1.0 - dyn_parity_nest[t]  / carrying_capacity) : r;

      real sc_d_only = (take_density_dependent == 1) ? (dyn_take_only[t]    / fmax(terminal_nesters, 1e-6)) : 1.0;
      real sc_d_ad   = (take_density_dependent == 1) ? (dyn_parity_adult[t] / fmax(terminal_nesters, 1e-6)) : 1.0;
      real sc_d_nst  = (take_density_dependent == 1) ? (dyn_parity_nest[t]  / fmax(terminal_nesters, 1e-6)) : 1.0;

      dyn_status_quo[t + 1]   = fmax(0.0, dyn_status_quo[t] * exp(r_sq + sigma_proc * z_env));
      dyn_take_only[t + 1]    = fmax(0.0, fmax(0.0, dyn_take_only[t]    - sc_d_only * take_arr_t) * exp(r_tk  + sigma_proc * z_env));
      dyn_parity_adult[t + 1] = fmax(0.0, fmax(0.0, dyn_parity_adult[t] - sc_d_ad   * take_arr_t) * exp(r_ad  + sigma_proc * z_env) + sc_d_ad  * arr_adult);
      dyn_parity_nest[t + 1]  = fmax(0.0, fmax(0.0, dyn_parity_nest[t]  - sc_d_nst  * take_arr_t) * exp(r_nst + sigma_proc * z_env) + sc_d_nst * arr_nest);

      if (carrying_capacity > 0.0) {
        dyn_status_quo[t + 1]   = fmin(carrying_capacity, dyn_status_quo[t + 1]);
        dyn_take_only[t + 1]    = fmin(carrying_capacity, dyn_take_only[t + 1]);
        dyn_parity_adult[t + 1] = fmin(carrying_capacity, dyn_parity_adult[t + 1]);
        dyn_parity_nest[t + 1]  = fmin(carrying_capacity, dyn_parity_nest[t + 1]);
      }

      if (dyn_status_quo[t + 1]   < quasi_ext_threshold) qext_dyn_sq = 1;
      if (dyn_take_only[t + 1]    < quasi_ext_threshold) qext_dyn_take = 1;
      if (dyn_parity_adult[t + 1] < quasi_ext_threshold) qext_dyn_parity_adult = 1;
      if (dyn_parity_nest[t + 1]  < quasi_ext_threshold) qext_dyn_parity_nest = 1;
    }
  }
}
