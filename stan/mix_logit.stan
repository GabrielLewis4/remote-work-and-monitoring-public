// Mixture-of-Gaussians random-coefficients logit: the paper's published model
// (cmdstan_mix_mod1 in the analysis code; published fit fit5_3, M = 6).
// The only change from the published code: the literal prior hyperparameters
// are data inputs (marked "prior hyperparameter" below). With the published
// values (PRIORS$published in R/config.R) this is the published model.
// Keep it identical to the analysis code apart from that change.
data {
  int<lower=1> N;            // Number of observations
  int<lower=1> J;            // Number of respondents
  int<lower=1> K1;            // Number of predictors in mixture
  int<lower=1> K2;          // Number of non-mixture predictors
  int<lower=1> M;            // Number of mixture components
  array[N] int<lower=1, upper=J> resp_id; // Respondent ID for each observation
  array[N] int<lower=0, upper=1> Y; // Binary outcome
  matrix[N, K1] X1;            // Matrix of predictors that will get mixture prior
  matrix[N, K2] X2;            // Matrix of 'fixed effects' predictors that will get non-mixture prior
  vector[N] lwage_diff;            // logwage variable

  // Prior hyperparameters (published values in comments)
  real<lower=0> gamma_prior_sd;     // gamma ~ normal(0, gamma_prior_sd)        [1]
  real<lower=0> beta2_prior_sd;     // beta2 ~ normal(0, beta2_prior_sd)        [1]
  real<lower=0> mu_prior_sd;        // mu[m] ~ normal(0, mu_prior_sd)           [0.5]
  real sigma_prior_loc;             // sigma[m] ~ lognormal(sigma_prior_loc,    [1]
  real<lower=0> sigma_prior_scale;  //                      sigma_prior_scale)  [0.5]
  real<lower=0> lkj_eta;            // L_corr[m] ~ lkj_corr_cholesky(lkj_eta)   [5]
  real<lower=0> dirichlet_alpha;    // pi ~ dirichlet(rep_vector(alpha, M))     [1]
}

parameters {
  simplex[M] pi;                          // Mixture weights
  array[M] vector[K1] mu;                        // Means of the mixture components
  array[M] cholesky_factor_corr[K1] L_corr;      // Cholesky factors of correlation matrices of mixture components
  array[M] vector<lower=0.001>[K1] sigma;            // Scales for each component
  array[J] vector[K1] beta1;                      // Respondent-specific coefficients
  vector[K2] beta2;
  real<lower=0> gamma;
}

model {
  //Priors on non-mixture coefficients
  gamma ~ normal(0, gamma_prior_sd);   // prior hyperparameter
  beta2 ~ normal(0, beta2_prior_sd);   // prior hyperparameter
  
  // Priors for mixture component parameters
  for (m in 1:M) {
    mu[m] ~ normal(0, mu_prior_sd);                            // prior hyperparameter
    sigma[m] ~ lognormal(sigma_prior_loc, sigma_prior_scale);  // prior hyperparameter
    L_corr[m] ~ lkj_corr_cholesky(lkj_eta);                    // prior hyperparameter
  }
  
  pi ~ dirichlet(rep_vector(dirichlet_alpha, M));   // prior hyperparameter
  
  vector[M] log_pi = log(pi); //Cache Log mixture weights
  
  //Construct cholesky factors of cluster covariances
  array[M] matrix[K1,K1] L_cov; 
  for (m in 1:M){
    L_cov[m] = diag_pre_multiply(sigma[m], L_corr[m]);
  }
  
  // Mixture prior for respondent-specific coefficients
  for (j in 1:J) {
   vector[M] lps = log_pi; //Update local variable with log mixture weights
    for (m in 1:M) {
      lps[m] += multi_normal_cholesky_lpdf(beta1[j] | mu[m], L_cov[m]);
    }
    target += log_sum_exp(lps);
  }
  
  // Logit likelihood
  vector[N] xb = gamma*lwage_diff + X2*beta2;
  for (n in 1:N) {
    xb[n] += dot_product(X1[n], beta1[resp_id[n]]);
  }
  Y ~ bernoulli_logit(xb);
}
generated quantities {
  vector[K1] beta1_sim;                     // Simulated coefficient vector
  {
    int z_sim = categorical_rng(pi);      // Sample a mixture component
    beta1_sim = multi_normal_cholesky_rng(mu[z_sim], diag_pre_multiply(sigma[z_sim], L_corr[z_sim]));
  }
  vector[K1] beta1_mean = rep_vector(0.0, K1);
  for (m in 1:M){
    beta1_mean += pi[m]*mu[m];
  }
}
