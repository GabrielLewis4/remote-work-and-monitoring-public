# Post-processing of a fit of stan/mix_logit.stan.
# Requires the tidyverse and population_summaries() (R/simulate_hyp_dat.R).

library(posterior)

# Population-level parameters, i.e. everything except the J x K1 matrix beta1.
POP_VARS <- c("gamma", "beta2", "pi", "mu", "sigma", "L_corr",
              "beta1_mean", "beta1_sim")

# Mixture weights sorted in decreasing order within each draw. Sorting removes
# label switching, so R-hat and ESS are meaningful for the sorted weights.
# (The analysis code ranks in increasing order; only the labelling differs.)
# pi: rvar of length M. Returns an rvar of length M with the same chains.
sort_pi <- function(pi) {
  sorted <- t(apply(draws_of(pi), 1, sort, decreasing = TRUE))
  rvar(sorted, nchains = nchains(pi))
}

# Label-invariant quantities for convergence diagnostics: gamma, beta2,
# mean WTP (beta1_mean / gamma), common WTP (beta2 / gamma), sorted weights.
invariant_draws <- function(pop_draws) {
  d <- as_draws_rvars(pop_draws)
  draws_rvars(
    gamma = d$gamma,
    beta2 = d$beta2,
    wtp_mean = d$beta1_mean / d$gamma,
    wtp2 = d$beta2 / d$gamma,
    pi_sorted = sort_pi(d$pi)
  )
}

# For each of n_draws posterior draws, simulate a pseudo-population of pop_n
# WTP vectors from the fitted mixture and compute population_summaries().
# These are the paper's population estimands ("Quantifying heterogeneity"),
# computed as in the analysis code but vectorized over individuals.
# Returns a tibble with one row per posterior draw.
simulate_pop_estimands <- function(pop_draws, n_draws = 1000, pop_n = 2000,
                                   seed = 1, pref_strength = 0.05) {
  set.seed(seed)
  d <- as_draws_rvars(pop_draws)
  M <- dim(d$mu)[1]
  K <- dim(d$mu)[2]

  # Draws as plain arrays: pi [S, M]; mu, sigma [S, M, K]; L [S, M, K, K]
  pi_a    <- draws_of(d$pi)
  mu_a    <- draws_of(d$mu)
  sigma_a <- draws_of(d$sigma)
  L_a     <- draws_of(d$L_corr)
  gamma_a <- as.vector(draws_of(d$gamma))

  draw_idx <- sample.int(length(gamma_a), size = min(n_draws, length(gamma_a)))

  rows <- map(draw_idx, \(s) {
    comp <- sample.int(M, size = pop_n, replace = TRUE, prob = pi_a[s, ])
    z <- matrix(rnorm(pop_n * K), nrow = pop_n, ncol = K)
    beta <- matrix(NA_real_, nrow = pop_n, ncol = K)
    for (m in seq_len(M)) {
      idx <- which(comp == m)
      if (length(idx) == 0) next
      # beta = mu_m + diag(sigma_m) L_m z ~ N(mu_m, Sigma_m), for each row z
      beta[idx, ] <- sweep(
        sweep(z[idx, , drop = FALSE] %*% t(L_a[s, m, , ]), 2, sigma_a[s, m, ], `*`),
        2, mu_a[s, m, ], `+`)
    }
    population_summaries(beta / gamma_a[s], pref_strength = pref_strength)
  })
  as_tibble(do.call(rbind, rows))
}

# Respondent-level WTP (beta1[j, ] / gamma): posterior mean and 95% interval,
# one row per respondent and quantity, keyed by analysis_id via id_map.
respondent_wtp <- function(fit, id_map) {
  d <- as_draws_rvars(fit$draws(variables = c("gamma", "beta1")))
  wtp <- d$beta1 / d$gamma                       # rvar [J, K1]
  wtp_names <- c("wtp_remote", "wtp_idm", "wtp_remote_idm")
  map(seq_along(wtp_names), \(k) {
    tibble(
      resp_id = seq_len(nrow(wtp)),
      quantity = wtp_names[k],
      post_mean = mean(wtp[, k]),
      q2.5 = as.vector(quantile(wtp[, k], 0.025)),
      q97.5 = as.vector(quantile(wtp[, k], 0.975))
    )
  }) |>
    list_rbind() |>
    left_join(id_map, by = "resp_id")
}

# Highest-density-region (HDR) grid for a 2-D sample xy (n x 2 matrix), as in
# the paper's heat map, which used eks::geom_contour_filled_ks on a ks kernel
# density estimate. With f the kernel density estimate, grid point g gets
#   hdr(g) := share of sample points X with f(X) >= f(g),
# the mass of the smallest HDR containing g. The contour hdr = p is the
# boundary of the p HDR, on a scale shared by samples with different density
# levels (so facets can share breaks).
hdr_grid <- function(xy, gridsize = 301) {
  fhat <- ks::kde(xy, gridsize = c(gridsize, gridsize))
  dens_at_points <- sort(predict(fhat, x = xy))
  grid <- expand.grid(x = fhat$eval.points[[1]], y = fhat$eval.points[[2]])
  # Number of points with density < f(g), subtracted from 1 as a share
  grid$hdr <- 1 - findInterval(as.vector(fhat$estimate), dens_at_points,
                               left.open = TRUE) / length(dens_at_points)
  as_tibble(grid)
}
