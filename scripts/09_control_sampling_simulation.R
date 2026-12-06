# ==============================================================================
# 09  COULD SAMPLING ALONE EXPLAIN THE DROP IN CONTROL DISSIMILARITY?
#     Multinomial simulation from a pooled control community
# ==============================================================================
#
# QUESTION
#   The mean Bray-Curtis dissimilarity among the three unimpacted (NI) stations fell
#   from about 0.47 in 2010 to about 0.37 in 2011 (the "background"). The gap to the
#   controls grew mostly because of that drop. Is the drop real, or could it come from
#   how the two years were sampled (about 100 animals per sample, different numbers
#   of genera, 2010 sizes reconstructed from percentages)?
#
# THE IDEA
#   Suppose the three NI stations were replicates of ONE community, so every
#   difference among them is just counting noise. Pool their animals into one
#   community, then draw three new samples of the same sizes as the real ones
#   (multinomial draws) and compute the same background. Repeat many times. This gives
#   the dissimilarity expected from sampling alone.
#   * If the observed background is close to the simulated one, the stations differ
#     about as much as counting noise would make them differ.
#   * If the simulated background drops between years by as much as the observed one,
#     the drop could be a sampling artifact.
#
# TWO SCENARIOS
#   A  Each year uses its own pooled NI community and its own sample sizes. This keeps
#      the genus richness and evenness of each year.
#   B  Both years use ONE shared community (NI animals of both years pooled) and only
#      the sample sizes differ. This isolates the effect of sample size.
#
# CAVEATS
#   * Samples are simulated for each layer separately, as in script 07, and the two
#     layers are averaged.
#   * 2010 sample sizes are reconstructed from percentages (script 05), so they are
#     approximate.
#   * Sampling noise is a floor: real differences among stations add to it.
#
# RUN
#   From the project root, after 01_data_prep.R and 07_genus_distance_by_year.R.
#
# OUTPUTS
#   outputs/tables/control_sampling_simulation.csv   observed and simulated backgrounds, drops,
#                                                    the halved/doubled 2010 check, and genus richness
#   outputs/figures/control_sampling_simulation.png

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

set.seed(5271)
n_sim <- 5000

# ---- 1. Counts for the NI samples ------------------------------------------
gen <- read_csv("data/processed/community_genus_long.csv", show_col_types = FALSE) |>
  filter(!is.na(genus))

# Same size reconstruction as script 05 (2010 gives percentages only).
recover_n <- function(p, lo = 20, hi = 300, tol = 0.1) {
  p <- p[p > 0]
  for (n in lo:hi) if (max(abs(p * n / 100 - round(p * n / 100))) < tol) return(n)
  round(100 / min(p))
}

counts <- gen |>
  mutate(n_sample = if_else(year == 2010, recover_n(raw_value), NA_real_), .by = sample) |>
  mutate(count = if_else(year == 2010, raw_value * n_sample / 100, raw_value)) |>
  filter(impact == "NI")

# One count matrix (3 NI samples x genera) per year and layer.
groups <- counts |> distinct(year, layer) |> arrange(year, layer)
mats <- lapply(seq_len(nrow(groups)), function(i) {
  d <- counts |> filter(year == groups$year[i], layer == groups$layer[i])
  m <- d |> select(sample, genus, count) |>
    pivot_wider(names_from = genus, values_from = count, values_fill = 0)
  as.matrix(m[, -1])
})
names(mats) <- paste(groups$year, groups$layer)
stopifnot(all(sapply(mats, nrow) == 3))

# ---- 2. Background from a set of counts -------------------------------------
# Bray-Curtis of the square root of percent composition, averaged over the 3 pairs.
bc <- function(x, y) sum(abs(x - y)) / sum(x + y)
background <- function(m) {
  y <- sqrt(100 * m / rowSums(m))
  mean(c(bc(y[1, ], y[2, ]), bc(y[1, ], y[3, ]), bc(y[2, ], y[3, ])))
}

observed <- sapply(mats, background)
obs_year <- tapply(observed, groups$year, mean)

# ---- 3. Simulation -----------------------------------------------------------
# Draw 3 new samples of the same sizes from a community with proportions `p`.
simulate_bg <- function(p, n_i) {
  m <- t(sapply(n_i, \(n) rmultinom(1, round(n), p)[, 1]))
  background(m)
}

# Scenario A: each year-layer uses its own pooled NI community.
pA <- lapply(mats, \(m) colSums(m) / sum(m))
# Scenario B: one shared community per layer, pooled over both years. Genera are
# matched by name so the two years share one probability vector.
all_genera <- sort(unique(counts$genus))
as_full <- function(m) { out <- setNames(numeric(length(all_genera)), all_genera); out[colnames(m)] <- colSums(m); out }
pB <- lapply(unique(groups$layer), function(l) {
  tot <- Reduce(`+`, lapply(mats[groups$layer == l], as_full))
  tot / sum(tot)
})
names(pB) <- unique(groups$layer)

sim <- replicate(n_sim, {
  a <- b <- numeric(nrow(groups))
  for (i in seq_len(nrow(groups))) {
    n_i <- rowSums(mats[[i]])
    a[i] <- simulate_bg(pA[[i]], n_i)
    pb <- pB[[groups$layer[i]]]
    names(pb) <- all_genera
    b[i] <- simulate_bg(pb, n_i)
  }
  c(A_2010 = mean(a[groups$year == 2010]), A_2011 = mean(a[groups$year == 2011]),
    B_2010 = mean(b[groups$year == 2010]), B_2011 = mean(b[groups$year == 2011]))
})
sim <- as_tibble(t(sim))

# ---- 4. Summaries ------------------------------------------------------------
q <- \(x) quantile(x, c(0.025, 0.975))
summ <- bind_rows(
  tibble(quantity = "Observed background", year = c(2010, 2011), mean = as.numeric(obs_year),
         lower = NA_real_, upper = NA_real_),
  tibble(quantity = "Simulated, scenario A (own community, own n)", year = c(2010, 2011),
         mean = c(mean(sim$A_2010), mean(sim$A_2011)),
         lower = c(q(sim$A_2010)[1], q(sim$A_2011)[1]), upper = c(q(sim$A_2010)[2], q(sim$A_2011)[2])),
  tibble(quantity = "Simulated, scenario B (shared community, own n)", year = c(2010, 2011),
         mean = c(mean(sim$B_2010), mean(sim$B_2011)),
         lower = c(q(sim$B_2010)[1], q(sim$B_2011)[1]), upper = c(q(sim$B_2010)[2], q(sim$B_2011)[2]))
)
drop <- tibble(
  quantity = c("Observed drop (2010 minus 2011)",
               "Simulated drop, scenario A", "Simulated drop, scenario B"),
  year = NA_real_,
  mean = c(obs_year["2010"] - obs_year["2011"], mean(sim$A_2010 - sim$A_2011), mean(sim$B_2010 - sim$B_2011)),
  lower = c(NA, q(sim$A_2010 - sim$A_2011)[1], q(sim$B_2010 - sim$B_2011)[1]),
  upper = c(NA, q(sim$A_2010 - sim$A_2011)[2], q(sim$B_2010 - sim$B_2011)[2])
)
result <- bind_rows(summ, drop)
# Share of simulated drops at least as large as the observed drop
result$p_sim_drop_ge_observed <- NA_real_
result$p_sim_drop_ge_observed[result$quantity == "Simulated drop, scenario A"] <-
  mean(sim$A_2010 - sim$A_2011 >= obs_year["2010"] - obs_year["2011"])
result$p_sim_drop_ge_observed[result$quantity == "Simulated drop, scenario B"] <-
  mean(sim$B_2010 - sim$B_2011 >= obs_year["2010"] - obs_year["2011"])
# Scenario A again with the reconstructed 2010 sample sizes halved and doubled, since
# those sizes are approximate. (Run after the main simulation so its results do not change.)
obs_drop <- obs_year["2010"] - obs_year["2011"]
sens_rows <- lapply(c(0.5, 2), function(s) {
  d <- replicate(2000, {
    a <- numeric(nrow(groups))
    for (i in seq_len(nrow(groups))) {
      n_i <- rowSums(mats[[i]]); if (groups$year[i] == 2010) n_i <- n_i * s
      a[i] <- simulate_bg(pA[[i]], n_i)
    }
    mean(a[groups$year == 2010]) - mean(a[groups$year == 2011])
  })
  tibble(quantity = paste0("Simulated drop, scenario A, 2010 sizes x ", s), year = NA_real_,
         mean = mean(d), lower = q(d)[1], upper = q(d)[2], p_sim_drop_ge_observed = mean(d >= obs_drop))
}) |> bind_rows()

# Number of genera in the pooled NI community (mean over the two layers)
richness <- tibble(quantity = "Genera in pooled NI community (mean over layers)", year = c(2010, 2011),
                   mean = as.numeric(tapply(sapply(mats, \(m) sum(colSums(m) > 0)), groups$year, mean)))
result <- bind_rows(result, sens_rows, richness)

write_csv(result, "outputs/tables/control_sampling_simulation.csv")

# ---- 5. Figure ---------------------------------------------------------------
plot_df <- sim |>
  pivot_longer(everything(), names_to = c("scenario", "year"), names_sep = "_", values_to = "background") |>
  mutate(scenario = recode(scenario, A = "A: own community, own sample sizes", B = "B: shared community, own sample sizes"))
obs_df <- tibble(year = c("2010", "2011"), background = as.numeric(obs_year))

ggsave("outputs/figures/control_sampling_simulation.png",
  ggplot(plot_df, aes(background, fill = year)) +
    geom_histogram(bins = 50, alpha = 0.6, position = "identity") +
    geom_vline(data = obs_df, aes(xintercept = background, colour = year), linewidth = 1, linetype = "dashed") +
    facet_wrap(~ scenario, ncol = 1) +
    labs(x = "Mean Bray-Curtis dissimilarity among the three NI stations", y = "Simulations",
         fill = "Year (simulated)", colour = "Year (observed)",
         subtitle = "Histograms: sampling noise alone. Dashed lines: observed background.") +
    theme_bw(),
  width = 7, height = 5.5, dpi = 300)

message("Done. Simulation table and figure written to outputs/.")
