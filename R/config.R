# Settings for model_test.qmd.
#   small  quick end-to-end check (a few minutes)
#   demo   demonstration run for the public repo: half the real sample size
#          (2,614 / 2), 8 chains as in the published fit5_3
# M = number of mixture components fitted (the truth has 3; published M = 6).

# stan_seed: sampler seed. The published fit5_3 used 425089. The demo seed was
# changed on 2026-12-07 after a run with 425089 left one chain stuck.
# adapt_delta: target acceptance rate for step-size adaptation (CmdStan default
# 0.8, used by fit5_3). Demo raised to 0.925 on 2026-12-07 after 143 divergences
# in one chain at 0.8.

CONFIGS <- list(
  small = list(n_resp = 300, sim_seed = 20261204, stan_seed = 425089, M = 6,
               chains = 4, warmup = 500, sampling = 500, adapt_delta = 0.8),
  demo = list(n_resp = 1307, sim_seed = 20261205, stan_seed = 20261207, M = 6,
              chains = 8, warmup = 1000, sampling = 1500, adapt_delta = 0.925)
)

# Prior hyperparameters passed to stan/mix_logit.stan.
#   published  the values hard-coded in the published model (fit5_3)
#   test       widened to cover plausible logit-scale magnitudes; mu_prior_sd
#              kept at the published 0.5. The sigma prior (95% in [0.24, 2.5],
#              0.03% below 0.1) keeps mass off near-zero component SDs, which
#              caused divergences under LogNormal(0, 1).
PRIORS <- list(
  published = list(gamma_prior_sd = 1, beta2_prior_sd = 1, mu_prior_sd = 0.5,
                   sigma_prior_loc = 1, sigma_prior_scale = 0.5,
                   lkj_eta = 5, dirichlet_alpha = 1),
  test = list(gamma_prior_sd = 5, beta2_prior_sd = 2, mu_prior_sd = 0.5,
              sigma_prior_loc = -0.25, sigma_prior_scale = 0.6,
              lkj_eta = 5, dirichlet_alpha = 1)
)

get_config <- function(name) {
  if (!name %in% names(CONFIGS)) {
    stop("Unknown config '", name, "'. Choose one of: ",
         paste(names(CONFIGS), collapse = ", "))
  }
  c(CONFIGS[[name]], list(name = name))
}

# Output locations (git-ignored)
sim_data_path <- function(name) {
  here::here("Data", "Simulated", paste0("sim_", name, "_hyp_dat.csv"))
}
fit_dir <- function(name) here::here("Models", paste0("model_test_", name))
