# ==============================================================================
# 08  COLONIZER MODEL WITH MEASURED CHEMISTRY (DOSE-RESPONSE)
#     Does the colonizer share follow sediment contamination instead of impact class?
# ==============================================================================
#
# WHY THIS SCRIPT EXISTS
#   Script 05 uses impact class (HI / MI / NI) as the predictor. Impact class is a
#   label; the hydrocarbon measurements are the quantity behind it. Here we replace
#   the class terms with one standardized environmental value E, which gives a
#   dose-response slope and uses fewer parameters (5 instead of 7).
#
# THE MODEL (same beta binomial likelihood as script 05)
#   y_st ~ BetaBinomial(n_st, p_st, kappa)
#   logit(p_st) = a + b * E_st + (c + d * E_st) * (year_t - 2010)
#       a  log odds of colonizers at an average-contamination station in 2010
#       b  dose-response slope in 2010 (change in log odds per SD of contamination)
#       c  yearly change at an average-contamination station
#       d  change in the slope by 2011. If stations were recovering along the
#          gradient, the slope would flatten and d would be negative.
#   E is standardized WITHIN each year (mean 0, SD 1 across the 9 stations), because
#   the chemistry at the controls differs a lot between years and may not have been
#   measured the same way. So E describes where a station ranks within its year.
#   Two choices of E: PC1 of the environmental PCA (script 06), and log10 TPH.
#
# WHAT IS COMPARED
#   AIC for: year-only (no predictor), impact class (script 05 model), PC1, log TPH.
#   All use the same 18 counts, so the AIC values are comparable.
#
# CHECK AGAINST glmmTMB
#   Each model is also fitted with glmmTMB (family = betabinomial) and the log
#   likelihoods, coefficients and dispersion are compared with the hand-written fit.
#
# RUN
#   From the project root, after scripts 01, 05 and 06.
#
# INPUT
#   outputs/tables/colonizer_model_data.csv, colonizer_model_data_sensitivity.csv (script 05),
#   outputs/tables/env_pca_scores.csv (script 06),
#   data/processed/env_stations.csv
#
# OUTPUTS
#   outputs/tables/colonizer_dose_response_estimates.csv  estimates and profile intervals
#   outputs/tables/colonizer_model_comparison.csv         AIC of the four models
#   outputs/tables/colonizer_glmmTMB_check.csv            hand-written vs glmmTMB
#   outputs/tables/colonizer_dose_response_sensitivity.csv  halved / doubled 2010 sizes
#   outputs/figures/colonizer_dose_response.png
#   outputs/figures/colonizer_dose_profiles.png

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(glmmTMB)

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

# ---- 1. Data ---------------------------------------------------------------
dat <- read_csv("outputs/tables/colonizer_model_data.csv", show_col_types = FALSE) |>
  left_join(read_csv("data/processed/env_stations.csv", show_col_types = FALSE) |>
              select(year, station, TPH), by = c("year", "station")) |>
  left_join(read_csv("outputs/tables/env_pca_scores.csv", show_col_types = FALSE) |>
              select(year, station, PC1), by = c("year", "station")) |>
  mutate(logTPH = log10(TPH), year0 = year - 2010,
         HI = as.numeric(impact == "HI"), MI = as.numeric(impact == "MI"))
stopifnot(nrow(dat) == 18, !anyNA(dat))

# Orient PC1 so that higher means more contaminated (the sign of a PC is arbitrary),
# then standardize both predictors within each year.
dat <- dat |>
  mutate(PC1 = PC1 * ifelse(cor(PC1, logTPH) < 0, -1, 1), .by = year) |>
  mutate(E_PC1 = as.numeric(scale(PC1)), E_TPH = as.numeric(scale(logTPH)), .by = year)

# ---- 2. Likelihood and fitting ---------------------------------------------
# X is the design matrix; the last element of `par` is log(kappa).
nll_bb <- function(par, d, X) {
  p <- plogis(drop(X %*% par[-length(par)]))
  kappa <- exp(par[length(par)])
  -sum(lchoose(d$n, d$y) + lbeta(d$y + p * kappa, d$n - d$y + (1 - p) * kappa) -
         lbeta(p * kappa, (1 - p) * kappa))
}

fit_bb <- function(d, X) {
  start <- c(qlogis(sum(d$y) / sum(d$n)), rep(0, ncol(X) - 1), log(20))
  optim(start, nll_bb, d = d, X = X, method = "BFGS", hessian = TRUE, control = list(maxit = 5000))
}

designs <- list(
  "Year only"            = list(X = cbind(a = 1, c = dat$year0),
                                f = cbind(y, n - y) ~ year0),
  "Impact class"         = list(X = cbind(a = 1, bHI = dat$HI, bMI = dat$MI, c = dat$year0,
                                          dHI = dat$HI * dat$year0, dMI = dat$MI * dat$year0),
                                f = cbind(y, n - y) ~ HI + MI + year0 + HI:year0 + MI:year0),
  "PC1 (dose-response)"  = list(X = cbind(a = 1, b = dat$E_PC1, c = dat$year0, d = dat$E_PC1 * dat$year0),
                                f = cbind(y, n - y) ~ E_PC1 + year0 + E_PC1:year0),
  "log TPH (dose-response)" = list(X = cbind(a = 1, b = dat$E_TPH, c = dat$year0, d = dat$E_TPH * dat$year0),
                                f = cbind(y, n - y) ~ E_TPH + year0 + E_TPH:year0)
)

fits <- lapply(designs, \(m) fit_bb(dat, m$X))
stopifnot(all(sapply(fits, \(f) f$convergence == 0)))

# ---- 3. AIC comparison -----------------------------------------------------
comparison <- tibble(
  model = names(fits),
  n_parameters = sapply(designs, \(m) ncol(m$X) + 1),   # + kappa
  neg_log_lik = sapply(fits, \(f) f$value)
) |>
  mutate(AIC = 2 * neg_log_lik + 2 * n_parameters, delta_AIC = AIC - min(AIC))
# Plain binomial version of the PC1 model (no kappa), to show the value of the extra spread.
nll_binom <- function(par, d, X) -sum(dbinom(d$y, d$n, plogis(drop(X %*% par)), log = TRUE))
fb <- optim(c(qlogis(sum(dat$y) / sum(dat$n)), rep(0, ncol(designs[["PC1 (dose-response)"]]$X) - 1)),
            nll_binom, d = dat, X = designs[["PC1 (dose-response)"]]$X, method = "BFGS", control = list(maxit = 5000))
stopifnot(fb$convergence == 0)
comparison <- bind_rows(comparison, tibble(model = "PC1, plain binomial", n_parameters = 4, neg_log_lik = fb$value,
                                         AIC = 2 * fb$value + 8, delta_AIC = NA_real_))
comparison$delta_AIC <- comparison$AIC - min(comparison$AIC)
write_csv(comparison, "outputs/tables/colonizer_model_comparison.csv")

# ---- 4. Check against glmmTMB ----------------------------------------------
check <- lapply(names(fits), function(nm) {
  tmb <- glmmTMB(designs[[nm]]$f, family = betabinomial(), data = dat)
  mine <- fits[[nm]]$par
  bind_rows(
    tibble(model = nm, quantity = "log likelihood", hand_written = -fits[[nm]]$value,
           glmmTMB = as.numeric(logLik(tmb))),
    tibble(model = nm, quantity = colnames(designs[[nm]]$X),
           hand_written = head(mine, -1), glmmTMB = unname(fixef(tmb)$cond)),
    tibble(model = nm, quantity = "kappa", hand_written = exp(tail(mine, 1)), glmmTMB = sigma(tmb))
  )
}) |> bind_rows() |> mutate(difference = hand_written - glmmTMB)
write_csv(check, "outputs/tables/colonizer_glmmTMB_check.csv")

# ---- 5. Profile likelihood intervals for the two dose-response models ------
cutoff_drop <- qchisq(0.95, 1) / 2

# Fix one parameter on a grid (+/- 5 SE), re-fit the others at each value, and read the
# 95% interval where the curve crosses the cutoff. Returns the interval and the curve.
profile_one <- function(idx, fit, d, X) {
  se <- sqrt(diag(solve(fit$hessian)))[idx]
  grid <- seq(fit$par[idx] - 5 * se, fit$par[idx] + 5 * se, length.out = 61)
  nll <- vapply(grid, function(v) {
    f <- function(rest) { par <- numeric(length(fit$par)); par[idx] <- v; par[-idx] <- rest; nll_bb(par, d, X) }
    optim(fit$par[-idx], f, method = "BFGS", control = list(maxit = 2000))$value
  }, numeric(1))
  lim <- fit$value + cutoff_drop
  edge <- function(side) {
    s <- if (side == "lo") grid <= fit$par[idx] else grid >= fit$par[idx]
    if (!any(nll[s] > lim)) return(NA_real_)
    approx(nll[s], grid[s], xout = lim, ties = mean)$y
  }
  list(ci = c(lower = edge("lo"), upper = edge("hi")),
       curve = tibble(value = grid, increase = nll - fit$value))
}

profs <- lapply(c("PC1 (dose-response)", "log TPH (dose-response)"), function(nm) {
  f <- fits[[nm]]; X <- designs[[nm]]$X
  lapply(seq_len(length(f$par)), \(i) profile_one(i, f, dat, X))
})
names(profs) <- c("PC1 (dose-response)", "log TPH (dose-response)")

est <- lapply(names(profs), function(nm) {
  f <- fits[[nm]]; pn <- c(colnames(designs[[nm]]$X), "log kappa")
  ci <- t(sapply(profs[[nm]], `[[`, "ci"))
  tibble(model = nm, parameter = pn, estimate = f$par, std_error = sqrt(diag(solve(f$hessian))),
         profile_lower = ci[, "lower"], profile_upper = ci[, "upper"])
}) |> bind_rows()
write_csv(est, "outputs/tables/colonizer_dose_response_estimates.csv")

# ---- 6. Halved / doubled 2010 sample sizes (PC1 model) ---------------------
# Script 05 rebuilt the counts with every reconstructed 2010 sample size halved and
# doubled. Refit the PC1 model on each version to see whether b and d move.
sens_dat <- read_csv("outputs/tables/colonizer_model_data_sensitivity.csv", show_col_types = FALSE) |>
  left_join(dat |> select(year, station, E_PC1), by = c("year", "station")) |>
  mutate(year0 = year - 2010)
sens <- lapply(c(0.5, 1, 2), function(s) {
  d <- sens_dat |> filter(scale_2010_n == s)
  X <- cbind(a = 1, b = d$E_PC1, c = d$year0, d = d$E_PC1 * d$year0)
  f <- fit_bb(d, X)
  tibble(scale_2010_n = s, converged = f$convergence == 0, b = f$par[2], d = f$par[4], kappa = exp(f$par[5]))
}) |> bind_rows()
write_csv(sens, "outputs/tables/colonizer_dose_response_sensitivity.csv")

# ---- 7. Figures ------------------------------------------------------------
# Fitted share against standardized PC1, one line per year (the lines are the model).
f <- fits[["PC1 (dose-response)"]]
grid <- expand_grid(E_PC1 = seq(-1.7, 2.0, length.out = 60), year = c(2010, 2011)) |>
  mutate(year0 = year - 2010,
         p = plogis(f$par[1] + f$par[2] * E_PC1 + (f$par[3] + f$par[4] * E_PC1) * year0))

dose_plot <- ggplot(dat, aes(E_PC1, y / n)) +
  geom_line(data = grid, aes(y = p), linewidth = 1) +
  geom_point(aes(colour = impact), size = 2.5) +
  facet_wrap(~ year) +
  labs(x = "Environmental PC1 (standardized within year; higher = more contaminated)",
       y = "Proportion of colonizer (c-p 1) animals", colour = "Impact",
       subtitle = "Points are stations; lines are the fitted beta-binomial dose-response") +
  theme_bw()
ggsave("outputs/figures/colonizer_dose_response.png", dose_plot, width = 7.5, height = 4.2, dpi = 300)

# Profile curves for the slope b and the change in slope d (PC1 model).
prof_df <- bind_rows(
  profs[["PC1 (dose-response)"]][[2]]$curve |> mutate(parameter = "b (slope in 2010)"),
  profs[["PC1 (dose-response)"]][[4]]$curve |> mutate(parameter = "d (change in slope by 2011)"))
mle_df <- tibble(parameter = c("b (slope in 2010)", "d (change in slope by 2011)"), est = f$par[c(2, 4)])
prof_plot <- ggplot(prof_df, aes(value, increase)) +
  geom_line() +
  geom_hline(yintercept = cutoff_drop, linetype = "dashed") +
  geom_vline(data = mle_df, aes(xintercept = est), colour = "grey50") +
  facet_wrap(~ parameter, scales = "free_x") +
  coord_cartesian(ylim = c(0, 6)) +
  labs(x = "Parameter value (log odds per SD of PC1)", y = "Increase in negative log likelihood",
       subtitle = "Dashed line marks the 95% profile likelihood cutoff") +
  theme_bw()
ggsave("outputs/figures/colonizer_dose_profiles.png", prof_plot, width = 8, height = 4, dpi = 300)

message("Done. Dose-response model tables and figures written to outputs/.")
