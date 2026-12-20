library(tidyverse)
library(posterior)

set.seed(6400)

macro_data <- read_csv(
  "data/raw/macro_raw.csv",
  show_col_types = FALSE
) %>%
  arrange(date)

stopifnot(
  nrow(macro_data) == 489,
  !anyNA(macro_data),
  identical(
    macro_data$date,
    seq.Date(
      as.Date("1985-01-01"),
      as.Date("2025-09-01"),
      by = "month"
    )
  )
)

model_data <- macro_data %>%
  mutate(
    ip_growth = 100 * (
      log(indpro) - lag(log(indpro))
    ),
    inflation = 100 * (
      log(cpi) - lag(log(cpi))
    ),
    policy_rate = fedfunds
  ) %>%
  select(
    date,
    ip_growth,
    inflation,
    policy_rate
  ) %>%
  drop_na()

write_csv(
  model_data,
  "data/processed/bvar_model_data.csv"
)

print(head(model_data))
print(summary(model_data))

Z <- model_data %>%
  select(
    ip_growth,
    inflation,
    policy_rate
  ) %>%
  as.matrix()

p <- 6

m <- ncol(Z)

T_obs <- nrow(Z)

Y <- Z[(p + 1):T_obs, , drop = FALSE]

X <- do.call(
  cbind,
  lapply(
    1:p,
    function(i) {
      Z[(p + 1 - i):(T_obs - i), , drop = FALSE]
    }
  )
)

X <- cbind(
  intercept = 1,
  X
)

colnames(X) <- c(
  "intercept",
  unlist(
    lapply(
      1:p,
      function(i) {
        paste0(
          colnames(Z),
          "_lag",
          i
        )
      }
    )
  )
)

n <- nrow(Y)

k <- ncol(X)

cat(
  "\n========================================\n"
)

cat("BVAR MODEL SETTINGS\n")

cat(
  "========================================\n"
)

cat("Observations:", n, "\n")
cat("Variables:", m, "\n")
cat("Lags:", p, "\n")
cat("Regressors per equation:", k, "\n")

lambda <- 0.2

prior_sd <- c(
  sd(Z[, "ip_growth"]),
  sd(Z[, "inflation"]),
  sd(diff(Z[, "policy_rate"]))
)

B0 <- matrix(
  0,
  nrow = k,
  ncol = m
)

B0[4, 3] <- 1

P0 <- diag(
  c(
    0.01,
    (
      rep(1:p, each = m) *
        rep(prior_sd, times = p) /
        lambda
    )^2
  )
)

S0 <- diag(prior_sd^2)

nu0 <- m + 2

Pn <- crossprod(X) + P0

Bn <- solve(
  Pn,
  crossprod(X, Y) + P0 %*% B0
)

residuals_bvar <- Y - X %*% Bn

prior_difference <- Bn - B0

Sn <- S0 +
  crossprod(residuals_bvar) +
  crossprod(
    prior_difference,
    P0 %*% prior_difference
  )

R_P <- chol(Pn)

n_chains <- 4

n_iter <- 3000

burn_in <- 1000

n_keep <- n_iter - burn_in

B_draws <- array(
  NA_real_,
  dim = c(
    k,
    m,
    n_keep,
    n_chains
  ),
  dimnames = list(
    colnames(X),
    colnames(Y),
    NULL,
    NULL
  )
)

Sigma_draws <- array(
  NA_real_,
  dim = c(
    m,
    m,
    n_keep,
    n_chains
  ),
  dimnames = list(
    colnames(Y),
    colnames(Y),
    NULL,
    NULL
  )
)

initial_scales <- c(
  0.25,
  0.5,
  2,
  4
)

for (chain in 1:n_chains) {
  
  cat(
    "\nRunning chain",
    chain,
    "of",
    n_chains,
    "\n"
  )
  
  Sigma <- S0 * initial_scales[chain]
  
  for (iter in 1:n_iter) {
    
    random_matrix <- matrix(
      rnorm(k * m),
      nrow = k,
      ncol = m
    )
    
    B <- Bn +
      backsolve(
        R_P,
        random_matrix
      ) %*% chol(Sigma)
    
    S_conditional <- Sn +
      crossprod(
        R_P %*% (B - Bn)
      )
    
    S_conditional <- (
      S_conditional + t(S_conditional)
    ) / 2
    
    Sigma <- solve(
      rWishart(
        n = 1,
        df = nu0 + n + k,
        Sigma = solve(S_conditional)
      )[, , 1]
    )
    
    Sigma <- (
      Sigma + t(Sigma)
    ) / 2
    
    if (iter > burn_in) {
      
      draw_id <- iter - burn_in
      
      B_draws[, , draw_id, chain] <- B
      
      Sigma_draws[, , draw_id, chain] <- Sigma
      
    }
    
    if (iter %% 500 == 0) {
      
      cat(
        "Iteration:",
        iter,
        "/",
        n_iter,
        "\n"
      )
      
    }
  }
}

B_mean <- apply(
  B_draws,
  c(1, 2),
  mean
)

Sigma_mean <- apply(
  Sigma_draws,
  c(1, 2),
  mean
)

cat(
  "\n========================================\n"
)

cat("POSTERIOR MEAN COEFFICIENTS\n")

cat(
  "========================================\n"
)

print(round(B_mean, 4))

cat(
  "\n========================================\n"
)

cat("POSTERIOR MEAN COVARIANCE MATRIX\n")

cat(
  "========================================\n"
)

print(round(Sigma_mean, 4))

diagnostic_list <- list()

for (i in 1:k) {
  
  for (j in 1:m) {
    
    draws <- B_draws[i, j, , ]
    
    parameter_name <- paste0(
      colnames(Y)[j],
      "_",
      colnames(X)[i]
    )
    
    diagnostic_list[[parameter_name]] <- tibble(
      parameter = parameter_name,
      posterior_mean = mean(draws),
      posterior_sd = sd(draws),
      lower_95 = unname(quantile(draws, 0.025)),
      upper_95 = unname(quantile(draws, 0.975)),
      rhat = posterior::rhat(draws),
      ess_bulk = posterior::ess_bulk(draws),
      ess_tail = posterior::ess_tail(draws)
    )
    
  }
}

for (i in 1:m) {
  
  for (j in 1:i) {
    
    draws <- Sigma_draws[i, j, , ]
    
    parameter_name <- paste0(
      "Sigma_",
      colnames(Y)[i],
      "_",
      colnames(Y)[j]
    )
    
    diagnostic_list[[parameter_name]] <- tibble(
      parameter = parameter_name,
      posterior_mean = mean(draws),
      posterior_sd = sd(draws),
      lower_95 = unname(quantile(draws, 0.025)),
      upper_95 = unname(quantile(draws, 0.975)),
      rhat = posterior::rhat(draws),
      ess_bulk = posterior::ess_bulk(draws),
      ess_tail = posterior::ess_tail(draws)
    )
    
  }
}

diagnostics <- bind_rows(diagnostic_list)

print(diagnostics, n = 15)

write_csv(
  diagnostics,
  "data/processed/mcmc_diagnostics.csv"
)

write_csv(
  as.data.frame(B_mean) %>%
    rownames_to_column("regressor"),
  "data/processed/posterior_coefficients.csv"
)

write_csv(
  as.data.frame(Sigma_mean) %>%
    rownames_to_column("variable"),
  "data/processed/posterior_covariance.csv"
)

bvar_results <- list(
  B_draws = B_draws,
  Sigma_draws = Sigma_draws,
  B_mean = B_mean,
  Sigma_mean = Sigma_mean,
  diagnostics = diagnostics,
  model_data = model_data,
  variables = colnames(Y),
  p = p,
  m = m,
  k = k,
  n = n,
  n_chains = n_chains,
  n_iter = n_iter,
  burn_in = burn_in,
  n_keep = n_keep,
  lambda = lambda,
  B0 = B0,
  P0 = P0,
  S0 = S0,
  nu0 = nu0
)

saveRDS(
  bvar_results,
  "data/processed/bvar_results.rds"
)

cat(
  "\n========================================\n"
)

cat("BAYESIAN VAR ESTIMATION COMPLETE\n")

cat(
  "========================================\n"
)

cat(
  "Observations:",
  n,
  "\n"
)

cat(
  "Number of chains:",
  n_chains,
  "\n"
)

cat(
  "Total posterior draws:",
  n_keep * n_chains,
  "\n"
)

cat(
  "Maximum R-hat:",
  round(max(diagnostics$rhat), 4),
  "\n"
)

cat(
  "Minimum Bulk ESS:",
  round(min(diagnostics$ess_bulk), 0),
  "\n"
)

cat(
  "Minimum Tail ESS:",
  round(min(diagnostics$ess_tail), 0),
  "\n"
)

cat(
  "All R-hat below 1.01:",
  all(diagnostics$rhat < 1.01),
  "\n"
)

cat(
  "\nResults saved in data/processed/\n"
)