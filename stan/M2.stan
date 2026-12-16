functions {
  real log_retention(real L, real U, real mu, real sigma) {
    // In the upper tail, subtract survival probabilities to avoid CDFs near 1.
    if (log(L) > mu)
      return log_diff_exp(lognormal_lccdf(L | mu, sigma),
                          lognormal_lccdf(U | mu, sigma));
    return log_diff_exp(lognormal_lcdf(U | mu, sigma),
                        lognormal_lcdf(L | mu, sigma));
  }
}
// M2: feedback changes the attentive log-median RT.
data {
  int<lower = 1> N;
  int<lower = 1> N_subj;
  array[N] int<lower = 1, upper = N_subj> subj;
  vector[N] F;  // feedback: -0.5 or +0.5
  vector[N] G;  // goal: -0.5 or +0.5
  vector[N] B;  // block centered at 3
  vector<lower = 200, upper = 3000>[N] rt;
}
transformed data {
  real L = 200;
  real U = 3000;
}
parameters {
  real<lower = 0, upper = 1> p_0;
  real alpha;
  real<lower = 0> Delta;
  real<lower = 0> sigma_A;
  real<lower = 0> sigma_L;
  real<lower = 0> tau_u;
  real<lower = 0> tau_v;
  vector[N_subj] z_u;
  vector[N_subj] z_v;
  real a_G;
  real a_B;
  real m_G;
  real m_B;
  real beta_S;
  real delta_S;
}
transformed parameters {
  real a = logit(p_0);
  real gamma = alpha + Delta;
  // Independent participant adjustments (Week 6, n400_varying_intercept.stan).
  vector[N_subj] u = z_u * tau_u;
  vector[N_subj] v = z_v * tau_v;
  vector[N] log_lik;

  for (n in 1:N) {
    real eta = a + u[subj[n]] + a_G * G[n] + a_B * B[n];
    real lodds_task = eta;
    real m = alpha + v[subj[n]] + m_G * G[n] + m_B * B[n];
    real mu = m + F[n] * (beta_S + delta_S * G[n]);

    // Two possible states for the same RT (Chapter 17, mixture_h2.stan).
    real log_h = log_sum_exp(
      log_inv_logit(lodds_task) + lognormal_lpdf(rt[n] | mu, sigma_A),
      log1m_inv_logit(lodds_task) + lognormal_lpdf(rt[n] | gamma, sigma_L));

    // Probability of retaining the RT in each state, then in the whole mixture.
    real log_Z_A = log_retention(L, U, mu, sigma_A);
    real log_Z_L = log_retention(L, U, gamma, sigma_L);
    real log_Z = log_sum_exp(log_inv_logit(lodds_task) + log_Z_A,
                             log1m_inv_logit(lodds_task) + log_Z_L);
    log_lik[n] = log_h - log_Z;
  }
}
model {
  target += beta_lpdf(p_0 | 8, 2);
  target += normal_lpdf(alpha | log(350), 0.15);
  target += normal_lpdf(Delta | 0, 0.5) - normal_lccdf(0 | 0, 0.5);
  target += normal_lpdf(sigma_A | 0.15, 0.05) - normal_lccdf(0 | 0.15, 0.05);
  target += normal_lpdf(sigma_L | 0.25, 0.10) - normal_lccdf(0 | 0.25, 0.10);
  target += normal_lpdf(tau_u | 0, 0.5) - normal_lccdf(0 | 0, 0.5);
  target += normal_lpdf(tau_v | 0, 0.15) - normal_lccdf(0 | 0, 0.15);
  target += std_normal_lpdf(z_u);
  target += std_normal_lpdf(z_v);
  target += normal_lpdf(a_G | 0, 0.5);
  target += normal_lpdf(a_B | 0, 0.20);
  target += normal_lpdf(m_G | 0, 0.075);
  target += normal_lpdf(m_B | 0, 0.03);
  target += normal_lpdf(beta_S | 0, 0.075);
  target += normal_lpdf(delta_S | 0, 0.075);

  // Use the same trial contributions for fitting and cross-validation.
  target += sum(log_lik);
}
generated quantities {
  array[N] real rt_pred;
  for (n in 1:N) {
    real eta = a + u[subj[n]] + a_G * G[n] + a_B * B[n];
    real p = inv_logit(eta);
    real m = alpha + v[subj[n]] + m_G * G[n] + m_B * B[n];
    real mu = m + F[n] * (beta_S + delta_S * G[n]);

    // Redraw both state and RT until the trial is retained.
    rt_pred[n] = 0;
    while (rt_pred[n] < L || rt_pred[n] > U) {
      int z = bernoulli_rng(p);
      if (z == 1)
        rt_pred[n] = lognormal_rng(mu, sigma_A);
      else
        rt_pred[n] = lognormal_rng(gamma, sigma_L);
    }
  }
}
