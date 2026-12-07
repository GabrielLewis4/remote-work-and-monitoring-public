# Simulate survey choice data with the same schema and design as the real
# `hyp_dat` (built by the paper's data-cleaning code), with choices generated
# by the mixture logit in stan/mix_logit.stan. Notation as in model_test.qmd:
#   Delta_i = beta_i / gamma   WTP for (remote, IDM, remote x IDM), log-wage units
#   lambda  = gamma * wtp2     common coefficients on (union, HR, ERG); Stan beta2
#   Pr(y_ij = 1) = logit^-1(x_ij' beta_i + z_ij' lambda + gamma (ln w^A_ij - ln w^B_ij))
# The true population is specified for Delta_i, and beta_i = gamma * Delta_i.

library(tidyverse)

# Coefficient names, in the column order the Stan model uses.
X1_VARS <- c("locat_diff", "monit_diff", "locat_monit")  # mixture (random) coefficients
X2_VARS <- c("union_diff", "hr_diff", "erg_diff")        # common coefficients

# True parameters ------------------------------------------------------------
# The mixture is specified in WTP space and scaled by gamma to give beta1.
# Component means, SDs and correlations are tuned so that population
# aggregates are close to the published estimates (see check_truth()).
# gamma and wtp2 are PLACEHOLDERS: the published posterior means were not
# available when this was written.
default_truth <- function() {
  wtp_mix <- list(
    pi = c(0.55, 0.25, 0.20),
    # Rows = components; columns = (remote, IDM, remote x IDM)
    mean = rbind(
      c( 0.31, -0.30, -0.02),   # like remote work, dislike IDM
      c( 0.12, -0.05, -0.02),   # mild preferences
      c(-0.20, -0.06, -0.05)    # prefer in-person work
    ),
    sd = rbind(
      c(0.15, 0.40, 0.06),
      c(0.10, 0.22, 0.05),
      c(0.10, 0.15, 0.05)
    ),
    # One correlation matrix per component (remote, IDM, remote x IDM)
    corr = list(
      corr3(r_ri = 0.1, r_rx = 0, r_ix = 0),
      corr3(r_ri = 0,   r_rx = 0, r_ix = 0),
      corr3(r_ri = 0,   r_rx = 0, r_ix = 0)
    )
  )
  # Implied aggregates (check_truth()) vs published:
  #   mean WTP remote 0.160 (0.16), IDM -0.189 (-0.19), remote x IDM -0.026 (-0.026)
  #   Pr(WTP remote > 0.05) 0.718 (0.72); Pr(bundle > 0.05) 0.376 (0.40)
  #   cor(WTP remote, WTP IDM) -0.21 (negative)
  list(
    gamma = 5,                                         # PLACEHOLDER
    wtp2  = c(union_diff = 0.05, hr_diff = 0.03, erg_diff = 0.02),  # PLACEHOLDER
    wtp_mix = wtp_mix
  )
}

# 3 x 3 correlation matrix from its three off-diagonal entries.
corr3 <- function(r_ri, r_rx, r_ix) {
  matrix(c(1,    r_ri, r_rx,
           r_ri, 1,    r_ix,
           r_rx, r_ix, 1), nrow = 3, byrow = TRUE)
}

# Draw n WTP vectors from the mixture. Returns list(component = length-n
# vector of component labels, wtp = n x 3 matrix).
draw_wtp <- function(n, wtp_mix) {
  M <- length(wtp_mix$pi)
  component <- sample.int(M, size = n, replace = TRUE, prob = wtp_mix$pi)
  wtp <- matrix(NA_real_, nrow = n, ncol = 3)
  for (m in seq_len(M)) {
    idx <- which(component == m)
    if (length(idx) == 0) next
    cov_m <- diag(wtp_mix$sd[m, ]) %*% wtp_mix$corr[[m]] %*% diag(wtp_mix$sd[m, ])
    wtp[idx, ] <- MASS::mvrnorm(n = length(idx), mu = wtp_mix$mean[m, ], Sigma = cov_m)
  }
  colnames(wtp) <- c("wtp_remote", "wtp_idm", "wtp_remote_idm")
  list(component = component, wtp = wtp)
}

# The paper's population estimands ("Quantifying heterogeneity"), computed
# from an n x 3 matrix of WTP draws (columns as in draw_wtp).
# pref_strength = WTP threshold for a "strong" preference (0.05 in the paper).
population_summaries <- function(wtp, pref_strength = 0.05) {
  r <- wtp[, 1]; i <- wtp[, 2]; x <- wtp[, 3]
  bundle <- r + i + x                         # remote + IDM vs in-person + moderate
  strong_remote <- r > pref_strength
  c(
    wtp_remote                        = mean(r),
    wtp_idm                           = mean(i),
    wtp_remote_idm                    = mean(x),
    wtp_idm_given_pref_remote         = mean(i[strong_remote]),
    wtp_remote_given_pref_no_idm      = mean(r[i < -pref_strength]),
    wtp_remote_dropped_50_by_idm      = mean(x[r > 0] < -0.5 * r[r > 0]),
    pref_remote_vs_inperson           = mean(strong_remote),
    pref_moderate_vs_high             = mean(i < -pref_strength),
    pref_remote_idm_vs_inperson_noidm = mean(bundle > pref_strength),
    pref_inperson_noidm_vs_remote_idm = mean(bundle < -pref_strength),
    switch_office_among_remote        = mean(bundle[strong_remote] < -pref_strength),
    reg_wtp_idm_remote                = unname(coef(lm.fit(cbind(1, r), i))[2]),
    reg_wtp_remote_idm                = unname(coef(lm.fit(cbind(1, i), r))[2]),
    cor_wtp_idm_remote                = cor(i, r)
  )
}

# Population estimands implied by a WTP mixture (Monte Carlo, n draws).
check_truth <- function(wtp_mix = default_truth()$wtp_mix, n = 1e6, seed = 1) {
  set.seed(seed)
  population_summaries(draw_wtp(n, wtp_mix)$wtp)
}

# Draw from N(mean, sd) truncated to [lower, upper] by inverse CDF.
rtruncnorm <- function(n, mean, sd, lower, upper) {
  p_lo <- pnorm(lower, mean = mean, sd = sd)
  p_hi <- pnorm(upper, mean = mean, sd = sd)
  qnorm(runif(n, min = p_lo, max = p_hi), mean = mean, sd = sd)
}

# Simulate hyp_dat ------------------------------------------------------------
# n_resp        respondents who answer at least one scenario
# n_scen        scenarios shown per respondent (9 in the survey)
# p_complete    share answering all scenarios; the rest answer the first k,
#               k ~ Uniform{1, ..., n_scen - 1}. 0.889 gives about 8.5 choices
#               per respondent, as in the real data (22,222 / 2,614).
# p_report_pay  share reporting a usable hourly pay (PLACEHOLDER: 0.75)
simulate_hyp_dat <- function(n_resp,
                             truth = default_truth(),
                             seed,
                             n_scen = 9,
                             p_complete = 0.889,
                             p_report_pay = 0.75) {
  set.seed(seed)

  # Survey wage design constants (paper, "Survey Design and Structure")
  pay_min <- 12.50; pay_max <- 200
  base_mean <- 3.6; base_var <- 0.49     # MA log-wage approximation
  job_var <- 0.0196                      # variance of job log-wage around base

  # Respondents ---------------------------------------------------------------
  wtp_draw <- draw_wtp(n_resp, truth$wtp_mix)
  beta1 <- truth$gamma * wtp_draw$wtp

  # Reported hourly pay: drawn from the MA approximation; missing for some.
  reported_pay <- exp(rnorm(n_resp, mean = base_mean, sd = sqrt(base_var)))
  reported_pay[runif(n_resp) > p_report_pay] <- NA_real_

  # Base log-wage: reported pay if usable, else a fresh draw from the MA
  # approximation. Clamped to the truncation interval so the truncated job
  # wage draws below stay numerically stable (this affects ~7% of fresh draws).
  usable <- !is.na(reported_pay) & reported_pay >= pay_min & reported_pay <= pay_max
  base_lwage <- if_else(usable, log(reported_pay),
                        rnorm(n_resp, mean = base_mean, sd = sqrt(base_var)))
  base_lwage <- pmin(pmax(base_lwage, log(pay_min)), log(pay_max))

  # Number of scenarios answered
  n_answered <- if_else(runif(n_resp) < p_complete, n_scen,
                        sample.int(n_scen - 1, size = n_resp, replace = TRUE))

  respondents <- tibble(
    analysis_id = sample.int(n_resp),      # random ids, as in the cleaning code
    main_job_pay_hourly = round(reported_pay, 2),
    base_lwage = base_lwage,
    n_answered = n_answered
  )

  # Choice scenarios ----------------------------------------------------------
  hyp <- respondents |>
    mutate(resp_row = row_number()) |>
    uncount(n_answered, .id = "q_number", .remove = FALSE)
  N <- nrow(hyp)

  draw_wage <- function() {
    round(exp(rtruncnorm(N, mean = hyp$base_lwage, sd = sqrt(job_var),
                         lower = log(pay_min), upper = log(pay_max))), 2)
  }
  draw_attr <- function() rbinom(N, size = 1, prob = 0.5)

  hyp <- hyp |>
    mutate(
      wage_A = draw_wage(), wage_B = draw_wage(),
      locat_A = draw_attr(), locat_B = draw_attr(),
      monit_A = draw_attr(), monit_B = draw_attr(),
      hr_A    = draw_attr(), hr_B    = draw_attr(),
      erg_A   = draw_attr(), erg_B   = draw_attr(),
      union_A = draw_attr(), union_B = draw_attr()
    ) |>
    # Difference and interaction columns, as in the cleaning code
    mutate(
      lwage_mean = (log(wage_A) + log(wage_B)) / 2,
      lwage_diff = log(wage_A) - log(wage_B),
      locat_diff = locat_A - locat_B,
      monit_diff = monit_A - monit_B,
      hr_diff    = hr_A - hr_B,
      erg_diff   = erg_A - erg_B,
      union_diff = union_A - union_B,
      union_locat = union_A * locat_A - union_B * locat_B,
      union_monit = union_A * monit_A - union_B * monit_B,
      union_hr    = union_A * hr_A    - union_B * hr_B,
      union_erg   = union_A * erg_A   - union_B * erg_B,
      hr_erg      = hr_A * erg_A      - hr_B * erg_B,
      hr_monit    = hr_A * monit_A    - hr_B * monit_B,
      erg_monit   = erg_A * monit_A   - erg_B * monit_B,
      locat_monit = locat_A * monit_A - locat_B * monit_B,
      union_wage  = union_A * (wage_A - mean(wage_A)) - union_B * (wage_B - mean(wage_B))
    )

  # Choices from the model ----------------------------------------------------
  # eta = utility difference u^A - u^B
  x1 <- as.matrix(hyp[, X1_VARS])
  x2 <- as.matrix(hyp[, X2_VARS])
  beta2 <- truth$gamma * truth$wtp2[X2_VARS]
  eta <- truth$gamma * hyp$lwage_diff +
    rowSums(x1 * beta1[hyp$resp_row, , drop = FALSE]) +
    as.vector(x2 %*% beta2)
  hyp <- hyp |>
    mutate(choice = rbinom(N, size = 1, prob = plogis(eta)),
           simulated = TRUE) |>
    select(analysis_id, q_number, choice, wage_A:union_wage,
           main_job_pay_hourly, simulated) |>
    arrange(analysis_id, q_number)

  # Respondent-level truth, keyed by analysis_id
  resp_truth <- tibble(
    analysis_id = respondents$analysis_id,
    component = wtp_draw$component
  ) |>
    bind_cols(as_tibble(wtp_draw$wtp)) |>
    arrange(analysis_id)

  list(data = hyp,
       truth = c(truth, list(beta2 = beta2, respondents = resp_truth,
                             seed = seed, n_resp = n_resp)))
}
