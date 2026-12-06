# ==============================================================================
# 10  ADDITIONAL CHECKS ON THE DISTANCE AND COLONIZER RESULTS
# ==============================================================================
#
# THREE CHECKS
#   A  Paired comparison of the six impacted stations. Each station contributes one
#      change between 2010 and 2011 (in distance to the controls, and in gap), so the
#      mixed model's assumptions are not needed. This is a simple t interval on six
#      numbers, with the caveat that all six share the same three controls.
#   B  Leave-one-control-out. Every impacted station is compared with the same three
#      NI stations, so the controls are a shared source of uncertainty. Here each NI
#      station is dropped in turn (the background then comes from the one remaining
#      pair) and the change in distance and gap is recalculated. We do not resample
#      controls with replacement, because with only three controls a duplicated
#      station gives a dissimilarity of zero and biases the background downward.
#   C  Simulate and recover for the colonizer dose-response model (script 08). Data
#      are simulated from the fitted PC1 model with the observed predictor values and
#      sample sizes, and the model is refitted to each. If the model is sound, the
#      estimates should be centred on the values used to simulate, and we can see how
#      often the interval for the change in slope (d) excludes zero with 18 observations.
#
# RUN
#   From the project root, after scripts 01, 05, 06 and 08.
#
# OUTPUTS
#   outputs/tables/control_checks.csv               checks A and B
#   outputs/tables/colonizer_simulate_recover.csv   check C

library(dplyr)
library(tidyr)
library(readr)
library(vegan)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

# ---- Checks A and B: distance and gap to the controls ------------------------
gen <- read_csv("data/processed/community_genus_long.csv", show_col_types = FALSE) |>
  filter(!is.na(genus)) |>
  mutate(pct = 100 * rel_abund / sum(rel_abund), .by = c(year, station, layer))

# Bray-Curtis between all samples of a year (square-root percent), as in script 07.
dms <- lapply(c(2010, 2011), function(yr) {
  d <- gen |> filter(year == yr)
  meta <- d |> distinct(station, impact, layer, sample)
  comm <- d |> select(sample, genus, pct) |>
    pivot_wider(names_from = genus, values_from = pct, values_fill = 0) |>
    slice(match(meta$sample, sample)) |> tibble::column_to_rownames("sample") |> as.matrix()
  list(meta = meta, dm = as.matrix(vegdist(sqrt(comm), method = "bray")))
})
names(dms) <- c("2010", "2011")

# Station-level distance, background and gap using the controls that remain after
# dropping the station(s) in `drop` (none = all three controls).
station_values <- function(drop = character()) {
  bind_rows(lapply(c(2010, 2011), function(yr) {
    meta <- dms[[as.character(yr)]]$meta; dm <- dms[[as.character(yr)]]$dm
    per_layer <- lapply(unique(meta$layer), function(l) {
      ctrl <- meta$sample[meta$impact == "NI" & meta$layer == l & !meta$station %in% drop]
      bg <- mean(dm[ctrl, ctrl][upper.tri(dm[ctrl, ctrl])])
      imp <- meta |> filter(impact != "NI", layer == l)
      tibble(station = imp$station, impact = imp$impact, year = yr,
             distance = sapply(imp$sample, \(s) mean(dm[s, ctrl])), background = bg)
    })
    bind_rows(per_layer) |>
      summarise(distance = mean(distance), background = mean(background), .by = c(station, impact, year)) |>
      mutate(gap = distance - background)
  }))
}

change_summary <- function(drop = character()) {
  v <- station_values(drop) |>
    pivot_wider(names_from = year, values_from = c(distance, background, gap)) |>
    mutate(d_distance = distance_2011 - distance_2010, d_gap = gap_2011 - gap_2010)
  list(stations = v,
       row = tibble(
         dropped_control = if (length(drop)) drop else "none",
         background_2010 = mean(v$background_2010), background_2011 = mean(v$background_2011),
         mean_change_distance_HI = mean(v$d_distance[v$impact == "HI"]),
         mean_change_gap_HI = mean(v$d_gap[v$impact == "HI"]),
         mean_change_distance_all6 = mean(v$d_distance), mean_change_gap_all6 = mean(v$d_gap)))
}

full <- change_summary()
ctrl_ids <- c("D019S", "LBNL17", "NF014")
stopifnot(all(ctrl_ids %in% dms[["2010"]]$meta$station[dms[["2010"]]$meta$impact == "NI"]))
loo <- bind_rows(lapply(ctrl_ids, \(k) change_summary(k)$row))

# Check A: paired t interval on the six station-level changes
paired <- function(x, label) {
  t <- t.test(x)
  tibble(check = "Paired comparison, six impacted stations", quantity = label, estimate = unname(t$estimate),
         lower = t$conf.int[1], upper = t$conf.int[2], p = t$p.value)
}
a_rows <- bind_rows(paired(full$stations$d_distance, "Change in distance to the controls (2011 minus 2010)"),
                    paired(full$stations$d_gap, "Change in gap (2011 minus 2010)"))

b_rows <- bind_rows(full$row, loo) |>
  pivot_longer(-dropped_control, names_to = "quantity", values_to = "estimate") |>
  mutate(check = "Leave-one-control-out") |>
  select(check, dropped_control, quantity, estimate)

write_csv(bind_rows(a_rows |> mutate(dropped_control = NA_character_), b_rows),
          "outputs/tables/control_checks.csv")

# ---- Check C: simulate and recover the colonizer dose-response model -----------
set.seed(3917)
n_sim <- 1000

dat <- read_csv("outputs/tables/colonizer_model_data.csv", show_col_types = FALSE) |>
  left_join(read_csv("outputs/tables/env_pca_scores.csv", show_col_types = FALSE) |>
              select(year, station, PC1), by = c("year", "station")) |>
  left_join(read_csv("data/processed/env_stations.csv", show_col_types = FALSE) |>
              select(year, station, TPH), by = c("year", "station")) |>
  mutate(logTPH = log10(TPH), year0 = year - 2010) |>
  mutate(PC1 = PC1 * ifelse(cor(PC1, logTPH) < 0, -1, 1), .by = year) |>
  mutate(E = as.numeric(scale(PC1)), .by = year)
stopifnot(nrow(dat) == 18, !anyNA(dat))
X <- cbind(a = 1, b = dat$E, c = dat$year0, d = dat$E * dat$year0)

nll_bb <- function(par, y, n, X) {
  p <- plogis(drop(X %*% par[1:4])); kappa <- exp(par[5])
  -sum(lchoose(n, y) + lbeta(y + p * kappa, n - y + (1 - p) * kappa) - lbeta(p * kappa, (1 - p) * kappa))
}
fit_bb <- function(y, n, X) {
  start <- c(qlogis((sum(y) + 0.5) / (sum(n) + 1)), 0, 0, 0, log(20))
  optim(start, nll_bb, y = y, n = n, X = X, method = "BFGS", hessian = TRUE, control = list(maxit = 5000))
}

truth <- fit_bb(dat$y, dat$n, X)$par       # values used to simulate
p_true <- plogis(drop(X %*% truth[1:4])); kappa_true <- exp(truth[5])

one_sim <- function() {
  p_i <- rbeta(18, p_true * kappa_true, (1 - p_true) * kappa_true)
  y <- rbinom(18, dat$n, p_i)
  f <- try(fit_bb(y, dat$n, X), silent = TRUE)
  if (inherits(f, "try-error") || f$convergence != 0) return(rep(NA_real_, 10))
  se <- try(sqrt(diag(solve(f$hessian))), silent = TRUE)
  if (inherits(se, "try-error") || anyNA(se)) return(rep(NA_real_, 10))
  c(f$par, se)
}
sims <- t(replicate(n_sim, one_sim()))
ok <- complete.cases(sims)
est <- sims[ok, 1:5]; se <- sims[ok, 6:10]
names(truth) <- c("a", "b", "c", "d", "log kappa"); colnames(est) <- colnames(se) <- names(truth)

recover <- tibble(
  parameter = names(truth),
  true_value = unname(truth),
  mean_estimate = colMeans(est),
  median_estimate = apply(est, 2, median),
  bias = colMeans(est) - truth,
  rmse = sqrt(colMeans((sweep(est, 2, truth))^2)),
  wald_coverage = sapply(names(truth), \(k) mean(abs(est[, k] - truth[k]) <= 1.96 * se[, k])),
  share_interval_excludes_zero = sapply(names(truth), \(k) mean(abs(est[, k]) > 1.96 * se[, k])),
  n_sim = n_sim, n_converged = sum(ok)
)
write_csv(recover, "outputs/tables/colonizer_simulate_recover.csv")

message("Done. Check tables written to outputs/tables/.")
