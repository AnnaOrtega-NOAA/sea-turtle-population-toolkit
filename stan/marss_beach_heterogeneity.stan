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
  // Independent beach-specific trends (same prior scale as pooled r)
  vector<lower=-1.0, upper=1.0>[n_sites] r_site;

  // Beach-specific initial states, process SDs, and state innovations
  vector[n_sites] eta0_site;
  vector<lower=1e-6, upper=1.0>[n_sites] sigma_proc;
  matrix<lower=-6.0, upper=6.0>[n_years - 1, n_sites] z_proc;

  // Site-specific monthly Fourier phenology and error terms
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
      eta_site[t, k_idx] = eta_site[t - 1, k_idx] + r_site[k_idx] +
                           sigma_proc[k_idx] * z_proc[t - 1, k_idx];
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
      mu_log_nests[t, k_idx] = eta_site[t, k_idx] + log(cf) + log_softmax(s_tmk) -
                               0.5 * square(sigma_X[k_idx]);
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
