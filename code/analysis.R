library(tidyverse)

results <- readRDS(
  "data/processed/bvar_results.rds"
)

B_draws <- results$B_draws
Sigma_draws <- results$Sigma_draws

p <- results$p
m <- results$m
n_keep <- results$n_keep
n_chains <- results$n_chains

variables <- results$variables

total_draws <- n_keep * n_chains

dir.create(
  "figures",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "data/processed",
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  identical(
    variables,
    c("ip_growth", "inflation", "policy_rate")
  ),
  dim(B_draws)[1] == 1 + m * p,
  dim(B_draws)[2] == m,
  dim(B_draws)[3] == n_keep,
  dim(B_draws)[4] == n_chains
)

cat(
  "Total posterior draws:",
  total_draws,
  "\n"
)

theme_blog <- function() {
  
  theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 18,
        color = "#172B4D"
      ),
      plot.subtitle = element_text(
        size = 12,
        color = "gray40",
        margin = margin(b = 15)
      ),
      strip.text = element_text(
        face = "bold",
        size = 12
      ),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(
        color = "gray90"
      ),
      panel.spacing = grid::unit(1.2, "lines"),
      legend.position = "bottom",
      plot.caption = element_text(
        color = "gray40",
        size = 10
      ),
      plot.margin = margin(15, 20, 15, 15)
    )
}

parameter_labels <- c(
  "Industrial Production Growth",
  "Inflation",
  "Federal Funds Rate"
)

coef_index <- match(
  "policy_rate_lag1",
  dimnames(B_draws)[[1]]
)

stopifnot(!is.na(coef_index))

trace_list <- list()

counter <- 1

for (j in seq_len(m)) {
  
  for (ch in seq_len(n_chains)) {
    
    coefficient_values <- as.numeric(
      B_draws[coef_index, j, , ch]
    )
    
    trace_list[[counter]] <- tibble(
      iteration = seq_len(n_keep),
      chain = paste("Chain", ch),
      parameter = parameter_labels[j],
      value = coefficient_values
    )
    
    counter <- counter + 1
    
  }
}

trace_data <- bind_rows(trace_list) %>%
  mutate(
    chain = factor(
      chain,
      levels = paste("Chain", seq_len(n_chains))
    ),
    parameter = factor(
      parameter,
      levels = parameter_labels
    )
  )

posterior_summary <- trace_data %>%
  group_by(parameter) %>%
  summarise(
    posterior_mean = mean(value),
    posterior_median = median(value),
    posterior_sd = sd(value),
    lower_95 = quantile(value, 0.025),
    upper_95 = quantile(value, 0.975),
    .groups = "drop"
  )

print(posterior_summary)

stopifnot(
  nrow(trace_data) == m * total_draws,
  isTRUE(
    all.equal(
      posterior_summary$posterior_mean,
      as.numeric(
        results$B_mean[coef_index, ]
      ),
      tolerance = 1e-8
    )
  )
)

write_csv(
  posterior_summary,
  "data/processed/posterior_summary.csv"
)

p2 <- ggplot(
  trace_data,
  aes(
    x = iteration,
    y = value,
    color = chain,
    group = interaction(parameter, chain)
  )
) +
  geom_line(
    linewidth = 0.25,
    alpha = 0.8
  ) +
  facet_grid(
    parameter ~ chain,
    scales = "free_y",
    labeller = labeller(
      parameter = label_wrap_gen(18)
    )
  ) +
  scale_color_manual(
    values = c(
      "#1F4E79",
      "#D97706",
      "#00897B",
      "#8E44AD"
    )
  ) +
  scale_x_continuous(
    breaks = c(0, 1000, 2000)
  ) +
  labs(
    title = "Do the MCMC Chains Converge?",
    subtitle = "Four independent chains for the first lag of the federal funds rate",
    x = "Iteration after burn-in",
    y = "Coefficient value",
    caption = "Bayesian VAR(6) | 2,000 retained draws per chain"
  ) +
  theme_blog() +
  theme(
    legend.position = "none",
    strip.text.y = element_text(
      angle = 0,
      size = 10
    ),
    strip.text.x = element_text(
      face = "bold",
      size = 11
    ),
    axis.text.x = element_text(
      size = 9
    ),
    axis.text.y = element_text(
      size = 9
    )
  )

print(p2)

ggsave(
  filename = "figures/mcmc_traceplots.png",
  plot = p2,
  width = 13,
  height = 8,
  dpi = 300,
  bg = "white"
)

density_list <- list()

for (j in seq_len(m)) {
  
  coefficient_values <- as.numeric(
    B_draws[coef_index, j, , ]
  )
  
  density_result <- density(
    coefficient_values,
    n = 1024
  )
  
  density_list[[j]] <- tibble(
    parameter = parameter_labels[j],
    x = density_result$x,
    y = density_result$y
  )
}

density_data <- bind_rows(density_list) %>%
  mutate(
    parameter = factor(
      parameter,
      levels = parameter_labels
    )
  )

p3 <- ggplot(
  density_data,
  aes(
    x = x,
    y = y,
    group = parameter
  )
) +
  geom_ribbon(
    aes(
      ymin = 0,
      ymax = y
    ),
    fill = "#8DB9DF",
    alpha = 0.65
  ) +
  geom_line(
    color = "#1F4E79",
    linewidth = 1
  ) +
  geom_vline(
    data = posterior_summary,
    aes(
      xintercept = posterior_mean
    ),
    color = "#C0392B",
    linewidth = 0.9
  ) +
  geom_vline(
    data = posterior_summary,
    aes(
      xintercept = lower_95
    ),
    color = "gray35",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  geom_vline(
    data = posterior_summary,
    aes(
      xintercept = upper_95
    ),
    color = "gray35",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  facet_wrap(
    ~ parameter,
    scales = "free",
    ncol = 1
  ) +
  labs(
    title = "How Uncertain Are the Estimated Coefficients?",
    subtitle = "Posterior distributions of the one-month lagged federal funds rate coefficient in each equation",
    x = "Coefficient value",
    y = "Posterior density",
    caption = "Red line: posterior mean | Dashed lines: 95% credible interval"
  ) +
  theme_blog()

print(p3)

ggsave(
  filename = "figures/posterior_distributions.png",
  plot = p3,
  width = 11,
  height = 9,
  dpi = 300,
  bg = "white"
)

horizon <- 36

shock_size <- 0.25

irf_draws <- array(
  NA_real_,
  dim = c(
    horizon + 1,
    m,
    total_draws
  ),
  dimnames = list(
    as.character(0:horizon),
    variables,
    NULL
  )
)

max_roots <- numeric(total_draws)

draw_id <- 0

for (ch in seq_len(n_chains)) {
  
  cat(
    "\nProcessing chain",
    ch,
    "of",
    n_chains,
    "\n"
  )
  
  for (draw in seq_len(n_keep)) {
    
    draw_id <- draw_id + 1
    
    B <- B_draws[, , draw, ch]
    
    Sigma <- Sigma_draws[, , draw, ch]
    
    impact_matrix <- t(
      chol(Sigma)
    )
    
    monetary_shock <- impact_matrix[, 3] *
      (
        shock_size / impact_matrix[3, 3]
      )
    
    A <- t(
      B[-1, , drop = FALSE]
    )
    
    companion_matrix <- matrix(
      0,
      nrow = m * p,
      ncol = m * p
    )
    
    companion_matrix[1:m, ] <- A
    
    if (p > 1) {
      
      companion_matrix[
        (m + 1):(m * p),
        1:(m * (p - 1))
      ] <- diag(m * (p - 1))
      
    }
    
    max_roots[draw_id] <- max(
      Mod(
        eigen(
          companion_matrix,
          only.values = TRUE
        )$values
      )
    )
    
    state <- numeric(m * p)
    
    state[1:m] <- monetary_shock
    
    irf_draws[1, , draw_id] <- state[1:m]
    
    for (h in seq_len(horizon)) {
      
      state <- as.numeric(
        companion_matrix %*% state
      )
      
      irf_draws[
        h + 1,
        ,
        draw_id
      ] <- state[1:m]
      
    }
    
    if (draw %% 500 == 0) {
      
      cat(
        "Processed:",
        draw,
        "/",
        n_keep,
        "\n"
      )
      
    }
  }
}

stopifnot(
  all(is.finite(irf_draws)),
  max(abs(irf_draws[1, 1, ])) < 1e-10,
  max(abs(irf_draws[1, 2, ])) < 1e-10,
  max(
    abs(irf_draws[1, 3, ] - shock_size)
  ) < 1e-10
)

stable_share <- mean(max_roots < 1)

cat(
  "\nStable posterior draws:",
  round(stable_share * 100, 2),
  "%\n"
)

cat(
  "Unstable posterior draws:",
  sum(max_roots >= 1),
  "\n"
)

irf_list <- list()

for (j in seq_len(m)) {
  
  response_matrix <- irf_draws[, j, ]
  
  irf_list[[j]] <- tibble(
    horizon = 0:horizon,
    variable = variables[j],
    
    median = apply(
      response_matrix,
      1,
      median
    ),
    
    mean = rowMeans(
      response_matrix
    ),
    
    lower_95 = apply(
      response_matrix,
      1,
      quantile,
      probs = 0.025
    ),
    
    upper_95 = apply(
      response_matrix,
      1,
      quantile,
      probs = 0.975
    ),
    
    lower_68 = apply(
      response_matrix,
      1,
      quantile,
      probs = 0.16
    ),
    
    upper_68 = apply(
      response_matrix,
      1,
      quantile,
      probs = 0.84
    ),
    
    probability_positive = rowMeans(
      response_matrix > 0
    )
  )
}

irf_summary <- bind_rows(irf_list)

stopifnot(
  nrow(irf_summary) == 3 * (horizon + 1),
  !anyNA(irf_summary),
  all(
    irf_summary$lower_95 <=
      irf_summary$median + 1e-12
  ),
  all(
    irf_summary$upper_95 >=
      irf_summary$median - 1e-12
  )
)

write_csv(
  irf_summary,
  "data/processed/irf_summary.csv"
)

irf_plot_data <- irf_summary %>%
  mutate(
    variable = factor(
      variable,
      levels = c(
        "ip_growth",
        "inflation",
        "policy_rate"
      ),
      labels = c(
        "Monthly Industrial Production Growth",
        "Monthly Inflation",
        "Federal Funds Rate"
      )
    )
  )

p4 <- ggplot(
  irf_plot_data,
  aes(
    x = horizon,
    y = median,
    group = variable
  )
) +
  geom_ribbon(
    aes(
      ymin = lower_95,
      ymax = upper_95
    ),
    fill = "#D6E6F5",
    alpha = 0.9
  ) +
  geom_ribbon(
    aes(
      ymin = lower_68,
      ymax = upper_68
    ),
    fill = "#7FAED6",
    alpha = 0.8
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray35",
    linewidth = 0.6
  ) +
  geom_line(
    color = "#173F5F",
    linewidth = 1.1
  ) +
  geom_point(
    data = irf_plot_data %>%
      filter(
        horizon %in% c(
          0, 1, 6, 12, 24, 36
        )
      ),
    color = "#173F5F",
    size = 2
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_y",
    ncol = 1
  ) +
  scale_x_continuous(
    breaks = seq(
      0,
      36,
      by = 3
    ),
    expand = expansion(
      mult = c(0.01, 0.02)
    )
  ) +
  labs(
    title = "What Happens After an Unexpected Rate Hike?",
    subtitle = "Economic responses to a 25-basis-point monetary policy shock",
    x = "Months after the shock",
    y = "Response (percentage points)",
    caption = "Dark blue line: posterior median | Dark shading: 68% credible interval | Light shading: 95% credible interval"
  ) +
  theme_blog()

print(p4)

ggsave(
  filename = "figures/impulse_response.png",
  plot = p4,
  width = 11,
  height = 10,
  dpi = 300,
  bg = "white"
)

key_results <- irf_summary %>%
  filter(
    horizon %in% c(
      0, 1, 2, 3, 6, 12, 18, 24, 36
    )
  ) %>%
  select(
    variable,
    horizon,
    median,
    lower_95,
    upper_95,
    probability_positive
  )

write_csv(
  key_results,
  "data/processed/irf_key_results.csv"
)

saveRDS(
  list(
    irf_draws = irf_draws,
    irf_summary = irf_summary,
    max_roots = max_roots,
    stable_share = stable_share,
    shock_size = shock_size,
    horizon = horizon
  ),
  "data/processed/irf_results.rds"
)

cat(
  "\n========================================\n"
)

cat("POSTERIOR COEFFICIENT SUMMARY\n")

cat(
  "========================================\n"
)

print(
  posterior_summary,
  width = Inf
)

cat(
  "\n========================================\n"
)

cat("IMPULSE RESPONSE RESULTS\n")

cat(
  "========================================\n"
)

print(
  key_results,
  n = 30,
  width = Inf
)

cat(
  "\n========================================\n"
)

cat("ANALYSIS COMPLETE\n")

cat(
  "========================================\n"
)

cat(
  "Total posterior draws:",
  total_draws,
  "\n"
)

cat(
  "Shock size:",
  shock_size,
  "percentage points\n"
)

cat(
  "Horizon:",
  horizon,
  "months\n"
)

cat(
  "Stable posterior draws:",
  round(stable_share * 100, 2),
  "%\n"
)

cat(
  "Maximum R-hat:",
  round(max(results$diagnostics$rhat), 4),
  "\n"
)

cat(
  "Minimum Bulk ESS:",
  round(min(results$diagnostics$ess_bulk)),
  "\n"
)

cat(
  "Minimum Tail ESS:",
  round(min(results$diagnostics$ess_tail)),
  "\n"
)

cat(
  "\nAll figures saved in figures/\n"
)

cat(
  "All results saved in data/processed/\n"
)