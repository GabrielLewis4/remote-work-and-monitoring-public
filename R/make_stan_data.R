# Build the data list for stan/mix_logit.stan from a hyp_dat-style tibble.
# Mirrors `data_stan_all` in the paper's analysis code: respondents are
# renumbered 1..J in increasing order of analysis_id. `priors` is one entry of
# PRIORS (R/config.R). Requires X1_VARS and X2_VARS (R/simulate_hyp_dat.R).

# Map from analysis_id to the Stan respondent index resp_id.
resp_id_map <- function(hyp_dat) {
  hyp_dat |>
    distinct(analysis_id) |>
    arrange(analysis_id) |>
    mutate(resp_id = row_number())
}

make_stan_data <- function(hyp_dat, priors, M = 6) {
  hyp_dat <- left_join(hyp_dat, resp_id_map(hyp_dat), by = "analysis_id")

  list(
    N = nrow(hyp_dat),
    J = max(hyp_dat$resp_id),
    K1 = length(X1_VARS),
    K2 = length(X2_VARS),
    M = M,
    resp_id = hyp_dat$resp_id,
    Y = hyp_dat$choice,
    X1 = as.matrix(hyp_dat[, X1_VARS]),
    X2 = as.matrix(hyp_dat[, X2_VARS]),
    lwage_diff = hyp_dat$lwage_diff
  ) |>
    c(priors)
}
