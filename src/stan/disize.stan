functions {
  // Horseshoe prior with the local scale (lambda) profiled out
  real profiled_horseshoe_lpdf(real coef, real tau) {
    // solve for optimal lambda
    real x_sq = square(coef / tau) + 1e-2; // + const to prevent kink at 0
    real lambda_sq = (x_sq + sqrt(square(x_sq) + 8 * x_sq)) / 4;

    // compute horseshoe log prior at optimal lambda
    return -x_sq / (2 * lambda_sq) - log1p(lambda_sq);
  }

  // Normal prior with a shared inverse-gamma variance integrated out
  real multi_cauchy_lpdf(vector coefs, real tau) {
    int n_coefs = num_elements(coefs); // # of coefficients sharing the variance
    real x_sq = dot_self(coefs) / square(tau);

    // compute multivariate Cauchy log prior kernel
    return -(n_coefs + 1) / 2.0 * log1p(x_sq);
  }

  real partial_posterior(
    // Thread-specific ----
    array[,] int counts_slice,
    int start,
    int end,
    // Shared ----
    int n_obs,
    int n_fe,
    matrix fe_design,
    int n_re,
    vector re_design_x,
    array[] int re_design_j,
    array[] int re_design_p,
    array[] int re_id,
    array[] int batch_id,
    int n_of,
    vector offsets,
    vector intercept,
    matrix fe_coefs,
    matrix re_coefs,
    real tau,
    int n_re_terms,
    array[] int re_start,
    vector sf,
    real iodisp
  ) {
    real log_prob = 0;
    vector[n_obs] log_mu;
    vector[n_obs] fe_effect;
    vector[n_obs] batch_effect = sf[batch_id];

    
    int n_slice_feats = end - start + 1; // # of features in slice
    for (i in 1 : n_slice_feats) {
      int feat_i = start + i - 1;

      // Priors
      // Horseshoe prior over fixed-effects
      for (k in 1 : n_fe) {
        log_prob += profiled_horseshoe_lpdf(fe_coefs[k, feat_i] | tau);
      }

      // Multivariate Cauchy prior over random-effects, with one variance per term
      for (t in 1 : n_re_terms) {
        log_prob += multi_cauchy_lpdf(
          re_coefs[re_start[t] : re_start[t + 1] - 1, feat_i] | tau
        );
      }

      // Effect from the experimental design
      log_mu = rep_vector(intercept[feat_i], n_obs);
      
      // Include offset if specified:
      if (n_of != 0) {
        log_mu += offsets;
      }

      // Fixed-effects
      if (n_fe != 0) {
        log_mu += fe_design * fe_coefs[ : , feat_i];
      }

      // Random-effects
      if (n_re != 0) {
        log_mu += csr_matrix_times_vector(
          n_obs,
          n_re,
          re_design_x,
          re_design_j,
          re_design_p,
          re_coefs[ : , feat_i]
        );
      }

      // Adjust for batch-effect
      log_mu += batch_effect;

      // Likelihood
      log_prob += neg_binomial_2_log_lpmf(counts_slice[i] | log_mu, iodisp);
    }
    return log_prob;
  }
}
data {
  // Dimensions ----
  int<lower=1> n_obs; // # of observations
  int<lower=1> n_feats; // # of features
  int<lower=0> n_fe; // # of fixed-effects per-gene
  int<lower=0> n_re; // # of random-effects per-gene
  int<lower=0> n_nz_re; // # of nonzero elements in the random-effects design matrix
  int<lower=0> n_re_terms; // # of random-effects terms
  int<lower=1> n_batches; // # of batches
  int<lower=0> n_of; // # of offsets
  
  // Offsets ----
  vector[n_of] offsets;

  // Design Matrices ----
  // fixed-effects
  matrix[n_obs, n_fe] fe_design;

  // random-effects
  vector[n_nz_re] re_design_x;
  array[n_nz_re] int re_design_j;
  array[n_obs + 1] int re_design_p;

  // Index Variables ----
  array[n_re] int<lower=1, upper=n_re_terms> re_id; // random-effects term membership
  array[n_obs] int<lower=1, upper=n_batches> batch_id; // batch membership

  // Response ----
  array[n_feats, n_obs] int<lower=0> counts; // counts matrix

  // Global Shrinkage ----
  real<lower=0> tau;

  // Configuration for Multi-threading ----
  int<lower=1> grainsize;
}
transformed data {
  // First coefficient of each random-effects term, which are stored in order
  array[n_re_terms + 1] int re_start = rep_array(1, n_re_terms + 1);
  for (k in 1 : n_re) {
    re_start[re_id[k] + 1] = k + 1;
  }
}
parameters {
  // Feature Expression ----
  vector[n_feats] intercept;
  matrix[n_fe, n_feats] fe_coefs;
  matrix[n_re, n_feats] re_coefs;

  // Batch Effect ----
  vector[n_batches] raw_sf;

  // Inverse Overdispersion ----
  // Capped, as it is otherwise unbounded when the design can fit every count
  real<lower=0, upper=100> iodisp;
}
transformed parameters {
  // Size Factors ----
  // Adjust by the number of features to place size factors on the same scale
  vector[n_batches] sf = log_softmax(raw_sf / sqrt(n_feats)) + log(n_batches);
}
model {
  // Parallel posterior eval ----
  target += reduce_sum(
    partial_posterior,
    counts,
    grainsize,
    // Shared ----
    n_obs,
    n_fe,
    fe_design,
    n_re,
    re_design_x,
    re_design_j,
    re_design_p,
    re_id,
    batch_id,
    n_of,
    offsets,
    intercept,
    fe_coefs,
    re_coefs,
    tau,
    n_re_terms,
    re_start,
    sf,
    iodisp
  );
}
