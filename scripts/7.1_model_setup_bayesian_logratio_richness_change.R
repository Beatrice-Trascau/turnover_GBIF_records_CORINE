##----------------------------------------------------------------------------##
# PAPER 2: CORINE LAND COVER CHANGES AND TURNOVER OF GBIF BIODIVERSITY RECORDS
# 7.1_model_setup_bayesian_logratio_richness_change
# This scripts contains code which sets up the models for the log richness
# change radio across all three land-cover changes and both occurrence
# groups (vascualr plants + birds)
##----------------------------------------------------------------------------##

# 1. SETUP ---------------------------------------------------------------------

## 1.1. Load packages ----------------------------------------------------------

library(here)
library(brms)
library(posterior)
library(bayesplot)
library(patchwork)
source(here("scripts", "0_setup.R"))

## 1.2. Global model settings --------------------------------------------------

# Total number of 100m x 100m pixels in a 15km x 15km cell (150 x 150 = 22,500)
total_pixels_per_cell <- 22500

# GP basis dimensions (see section # 3.)
gp_k <- 40

# Reference period
time_ref <- "2000-2006"

# Time factor levels
time_levels <- c("2000-2006", "2006-2012", "2012-2018")

# Shared predictors
preds <- paste("lc_change_prop + lc_nochange_prop +",
                 "delta_recorder_effort + log_recorder_effort + lc_time_period")
gp_term <- paste0("gp(x, y, k = ", gp_k, ", c = 5/4)")

## 1.3. Model specifications ---------------------------------------------------

# One row per land-cover change x taxon combination
model_specs <- tibble::tribble(~id, ~group, ~transition,
                               "plants_FTWS", "plants", "FTWS",
                               "birds_FTWS", "birds", "FTWS",
                               "plants_TWSF", "plants", "TWSF",
                               "birds_TWSF", "birds", "TWSF",
                               "plants_urban", "plants", "urban",
                               "birds_urban", "birds", "urban")

## 1.4. Load data --------------------------------------------------------------

# Turnover data for plants
load(here("data", "derived_data", 
          "vascular_plants_turnover_all_land_cover_climate_15km.rda"))

# Turnover data for birds
load(here("data", "derived_data", 
          "bird_turnover_all_land_cover_climate_15km.rda"))

# Rename the turnover data so that it is easier to deal with
plants_richness <- vascular_plants_turnover_with_climate
birds_richness  <- birds_turnover_with_climate

## 1.5. Helper function --------------------------------------------------------

# Build the modelling data for one group/transition. Computes the log richness
# ratio, selects the relevant land-cover columns, derives proportions and log
# recorder effort, standardises the four continuous predictors, and keeps raw
# (_raw) copies for back-transforming the prediction-figure axes.
prep_logratio <- function(raw_df, transition){
  
  cols <- switch(transition,
                 FTWS  = c(nochange = "Forest no change", change = "Forest to TWS"),
                 TWSF  = c(nochange = "TWS no change",    change = "TWS to Forest"),
                 urban = c(nochange = "Urban_no_change",  change = "all_to_urban"),
                 stop("Unknown transition: ", transition))
  nochange_col <- cols[["nochange"]]
  change_col   <- cols[["change"]]
  
  raw_df |>
    mutate(
      lc_nochange = case_when(
        lc_time_period == "2000-2006" ~ .data[[paste0("2000-2006_", nochange_col)]],
        lc_time_period == "2006-2012" ~ .data[[paste0("2006-2012_", nochange_col)]],
        lc_time_period == "2012-2018" ~ .data[[paste0("2012-2018_", nochange_col)]],
        TRUE ~ NA_real_),
      lc_change = case_when(
        lc_time_period == "2000-2006" ~ .data[[paste0("2000-2006_", change_col)]],
        lc_time_period == "2006-2012" ~ .data[[paste0("2006-2012_", change_col)]],
        lc_time_period == "2012-2018" ~ .data[[paste0("2012-2018_", change_col)]],
        TRUE ~ NA_real_)) |>
    # both counts must be > 0 for the log ratio (confirmed: none are 0)
    filter(!is.na(x) & !is.na(y), total_spp_before > 0, total_spp_after > 0) |>
    mutate(lc_time_period = factor(lc_time_period, levels = time_levels),
           log_ratio = log(total_spp_after / total_spp_before),
           log_recorder_effort = log(recorder_effort),
           lc_nochange_prop    = lc_nochange / total_pixels_per_cell,
           lc_change_prop      = lc_change / total_pixels_per_cell,
           lc_change_prop_raw        = lc_change_prop,
           lc_nochange_prop_raw      = lc_nochange_prop,
           delta_recorder_effort_raw = delta_recorder_effort,
           log_recorder_effort_raw   = log_recorder_effort) |>
    mutate(across(c(lc_change_prop, lc_nochange_prop,
                    delta_recorder_effort, log_recorder_effort),
                  ~ as.numeric(scale(.)))) |>
    select(log_ratio, x, y, lc_time_period,
           lc_change_prop, lc_nochange_prop, delta_recorder_effort, log_recorder_effort,
           ends_with("_raw"))
}

## 1.6. Priors -----------------------------------------------------------------

# Use weakly-informative priors
sn_priors <- c(set_prior("normal(0, 1)", class = "b"),
               set_prior("normal(0, 1)", class = "b", dpar = "sigma"),
               set_prior("normal(0, 4)", class = "alpha"))

# 2. FIT FINAL MODELS ----------------------------------------------------------

# skew-normal on the log ratio + dispersion submodel (sigma ~ predictors) +
# spatial GP at k = 40. iter = 4000; init = 0 avoids the skew-normal
# initialisation failure (log-density -Inf at random starts).

for (this_id in model_specs$id) {
  
  message("=== Fitting ", this_id, " ===")
  spec   <- model_specs[model_specs$id == this_id, ]
  raw_df <- if (spec$group == "plants") plants_richness else birds_richness
  dat    <- prep_logratio(raw_df, spec$transition)
  
  fit <- brm(
    formula = bf(as.formula(paste0("log_ratio ~ ", preds, " + ", gp_term)),
                 as.formula(paste0("sigma ~ ", preds))),
    data    = dat, family = skew_normal(), prior = sn_priors,
    chains  = 4, iter = 4000, cores = 4, seed = 1234,
    control = list(adapt_delta = 0.99), init = 0, backend = "cmdstanr")
  
  saveRDS(fit, here("data", "models", "final",
                    paste0("bayes_richness_logratio_", this_id, "_skewnormal.rds")))
}

# 3. CONVERGENCE AND POSTERIOR PREDICTIVE CHECKS -------------------------------

# Run the checks
for (this_id in model_specs$id) {
  
  fit <- readRDS(here("data", "models", "final",
                      paste0("bayes_richness_logratio_", this_id, "_skewnormal.rds")))
  
  ds    <- summarise_draws(fit)
  n_div <- sum(nuts_params(fit) |> filter(Parameter == "divergent__") |> pull(Value))
  a     <- ds[ds$variable == "alpha", ]
  message(sprintf("%-13s max Rhat %.3f | min ESS %d | divergences %d | alpha %.2f",
                  this_id, max(ds$rhat, na.rm = TRUE),
                  round(min(ds$ess_bulk, na.rm = TRUE)), n_div,
                  if (nrow(a)) a$mean else NA_real_))
  
  # posterior predictive checks: a) density, b) sd, c) mean, d) median
  p_dist <- pp_check(fit, ndraws = 100) 
  p_sd <- pp_check(fit, type = "stat", stat = "sd")
  p_mean <- pp_check(fit, type = "stat", stat = "mean")
  p_median <- pp_check(fit, type = "stat", stat = "median")
  
  # combine as a), b), c) and d) and save one figure per model
  checks_fig <- p_dist + p_sd +
    p_mean + p_median +
    plot_annotation(tag_levels = "a")
  
  # inspect figure
  print(checks_fig)
  
  # save figure
  ggsave(here("figures", paste0("SupplementaryFigure_richness_change_ppcheck_", this_id, ".png")),
         checks_fig, width = 10, height = 4.5, dpi = 300, bg = "white")
  
}

# 4. MODEL PREDICTION FIGURE ---------------------------------------------------

# Predicted log richness ratio across each predictor's observed range
# The other continuous predictors are held at their mean (0 standardised)

## 4.1. Generate predictions ---------------------------------------------------

# List of the continuous predictors
cont_preds  <- c("lc_change_prop", "lc_nochange_prop",
                 "delta_recorder_effort", "log_recorder_effort")

# List of labels for the predictors
cont_labels <- c(lc_change_prop = "Land-cover change\n(proportion of cell)",
                 lc_nochange_prop = "Land-cover no change\n(proportion of cell)",
                 delta_recorder_effort = "\u0394 recorder effort",
                 log_recorder_effort = "log recorder effort")

# Create empty lists for the predictions
cont_rows <- list()
time_rows <- list()
point_rows <- list()
presid_rows <- list()

# Loop through predictors
for (this_id in model_specs$id) {
  
  spec <- model_specs[model_specs$id == this_id, ]
  raw_df <- if (spec$group == "plants") plants_richness else birds_richness
  dat <- prep_logratio(raw_df, spec$transition)
  fit <- readRDS(here("data", "models", "final",
                         paste0("bayes_richness_logratio_", this_id, "_skewnormal.rds")))
  
  base <- tibble::tibble(lc_change_prop = 0, lc_nochange_prop = 0,
                         delta_recorder_effort = 0, log_recorder_effort = 0,
                         lc_time_period = factor(time_ref, levels = time_levels),
                         x = mean(dat$x), y = mean(dat$y))
  
  # full fitted values (all observed predictors incl GP) - for partial residuals
  yhat_full <- colMeans(posterior_epred(fit, newdata = dat))
  resid_full <- dat$log_ratio - yhat_full
  
  for (p in cont_preds) {
    raw <- dat[[paste0(p, "_raw")]]
    grid_raw <- seq(min(raw), max(raw), length.out = 100)
    nd <- base[rep(1, 100), ]
    nd[[p]] <- (grid_raw - mean(raw)) / sd(raw)
    ep <- posterior_epred(fit, newdata = nd)
    cont_rows[[length(cont_rows) + 1]] <- tibble::tibble(
      id = this_id, group = spec$group, transition = spec$transition,
      predictor = p, x_value = grid_raw,
      est = apply(ep, 2, median),
      lwr = apply(ep, 2, quantile, 0.025),
      upr = apply(ep, 2, quantile, 0.975))
    
    # overlay A: raw observed points (raw predictor vs observed log ratio)
    point_rows[[length(point_rows) + 1]] <- tibble::tibble(
      id = this_id, group = spec$group, transition = spec$transition,
      predictor = p, x_value = raw, value = dat$log_ratio)
    
    # overlay B: partial residuals (partial prediction at each observed value of
    # p, with this observation's full-model residual added back)
    nd_obs       <- base[rep(1, nrow(dat)), ]
    nd_obs[[p]]  <- dat[[p]]
    pred_partial <- colMeans(posterior_epred(fit, newdata = nd_obs))
    presid_rows[[length(presid_rows) + 1]] <- tibble::tibble(
      id = this_id, group = spec$group, transition = spec$transition,
      predictor = p, x_value = raw, value = pred_partial + resid_full)
  }
  
  nd_t <- base[rep(1, length(time_levels)), ]
  nd_t$lc_time_period <- factor(time_levels, levels = time_levels)
  ep_t <- posterior_epred(fit, newdata = nd_t)
  time_rows[[length(time_rows) + 1]] <- tibble::tibble(
    id = this_id, group = spec$group, transition = spec$transition,
    period = factor(time_levels, levels = time_levels),
    est = apply(ep_t, 2, median),
    lwr = apply(ep_t, 2, quantile, 0.025),
    upr = apply(ep_t, 2, quantile, 0.975))
}

# Function to combine continuous predictions and add display labels (taxon + transition)
add_labels <- function(df, with_pred = TRUE){
  df <- df |>
    mutate(taxon = dplyr::recode(group, plants = "Vascular plants", birds = "Birds"),
           transition = dplyr::recode(transition, FTWS = "Forest \u2192 TWS",
                                      TWSF = "TWS \u2192 Forest", urban = "All \u2192 Artificial Structures"),
           transition = factor(transition,
                               levels = c("Forest \u2192 TWS", "TWS \u2192 Forest", "All \u2192 Artificial Structures")))
  if (with_pred) df <- df |>
      mutate(label = factor(cont_labels[predictor], levels = unname(cont_labels)))
  df
}

# Combine the predictions
cont_df   <- add_labels(bind_rows(cont_rows))
points_df <- add_labels(bind_rows(point_rows))
presid_df <- add_labels(bind_rows(presid_rows))
time_df   <- add_labels(bind_rows(time_rows), with_pred = FALSE) |>
  mutate(period = dplyr::recode(period, "2000-2006" = "2000\u20132006",
                                "2006-2012" = "2006\u20132012", "2012-2018" = "2012\u20132018"))

# Define taxon colours
taxon_cols <- c("Vascular plants" = "#1B7837", "Birds" = "#762A83")

## 4.2. Predictor figure -------------------------------------------------------

# Transitions (rows) x predictor (cols), taxa in the same panel
p_cont <- ggplot(cont_df, aes(x_value, est, color = taxon, fill = taxon)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.7) +
  facet_grid(transition ~ label, scales = "free_x",
             labeller = labeller(transition = label_wrap_gen(width = 16))) +
  scale_color_manual(values = taxon_cols) +
  scale_fill_manual(values = taxon_cols) +
  labs(x = NULL, y = "Predicted Change in Species Richness\nlog(after / before)",
       color = NULL, fill = NULL) +
  theme_bw(base_size = 14, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        strip.clip = "off",
        legend.position = "top")

# Inspect figure
print(p_cont)

# Save figure to file
ggsave(here("figures", "Fig4a_predicted_logratio_continuous.png"),
       p_cont, width = 11, height = 6.5, dpi = 300, bg = "white")

### 4.2.1. Overlay A: raw observed points --------------------------------------

# Plot the same figure with raw data points added
p_cont_raw <- ggplot(cont_df, aes(x_value, est, color = taxon, fill = taxon)) +
  geom_point(data = points_df, aes(x = x_value, y = value, color = taxon),
             inherit.aes = FALSE, alpha = 0.08, size = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.7) +
  facet_grid(transition ~ label, scales = "free_x",
             labeller = labeller(transition = label_wrap_gen(width = 16))) +
  scale_color_manual(values = taxon_cols) +
  scale_fill_manual(values = taxon_cols) +
  labs(x = NULL, y = "Predicted Change in Species Richness\nlog(after / before)",
       color = NULL, fill = NULL) +
  theme_bw(base_size = 14, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        strip.clip = "off",
        legend.position = "top")

# Inspect figure
print(p_cont_raw)

### 4.2.2. Overlay B: partial residuals ----------------------------------------

# Plot the same figure as above with partial residuals: each observation's
# full-model residual is added to the partial-effect prediction, which strips out
# the other predictors and the spatial term so the points scatter around the curve
# by unexplained variation only.
p_cont_presid <- ggplot(cont_df, aes(x_value, est, color = taxon, fill = taxon)) +
  geom_point(data = presid_df, aes(x = x_value, y = value, color = taxon),
             inherit.aes = FALSE, alpha = 0.08, size = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.7) +
  facet_grid(transition ~ label, scales = "free_x",
             labeller = labeller(transition = label_wrap_gen(width = 16))) +
  scale_color_manual(values = taxon_cols) +
  scale_fill_manual(values = taxon_cols) +
  labs(x = NULL, y = "Predicted Change in Species Richness\nlog(after / before)",
       color = NULL, fill = NULL) +
  theme_bw(base_size = 14, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        strip.clip = "off",
        legend.position = "top")

# Inspect figure
print(p_cont_presid)

## 4.3. Time-period figure -----------------------------------------------------

p_time <- ggplot(time_df, aes(period, est, color = taxon)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_pointrange(aes(ymin = lwr, ymax = upr),
                  position = position_dodge(width = 0.4), size = 0.45) +
  facet_wrap(~ transition, nrow = 1) +
  scale_color_manual(values = taxon_cols) +
  labs(x = "Time period", y = "Predicted Change in Species Richness\nlog(after / before)",
       color = NULL) +
  theme_bw(base_size = 14, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        strip.clip = "off",
        legend.position = "top")

# Inspect figure
print(p_time)

# Save figure to file
ggsave(here("figures", "Fig4b_predicted_logratio_time.png"),
       p_time, width = 9, height = 3.5, dpi = 300, bg = "white")

## 4.4. Combine figure (raw points) --------------------------------------------

# Combine plot panels
combined_fig_raw <- p_cont_raw / p_time +
  plot_layout(heights = c(3, 1.4)) +
  plot_annotation(tag_levels = "a")

# Save figure as both .png and .pdf
ggsave(here("figures", "Fig4_richness_change_predicted_logratio_all_predictors.png"),
       combined_fig_raw, width = 11, height = 9.5, dpi = 300, bg = "white")
ggsave(here("figures", "Fig4_richness_change_predicted_logratio_all_predictors.pdf"),
       combined_fig_raw, width = 11, height = 9.5, dpi = 300, bg = "white")

## 4.5. Combine figure (partial residuals) ------------------------------------

# Combine plot panels
combined_fig_residuals <- p_cont_presid / p_time +
  plot_layout(heights = c(3, 1.4)) +
  plot_annotation(tag_levels = "a")

# Save figure to use in supplementary information
ggsave(here("figures", "Supplementary_Figure9_richness_change_predicted_logratio_all_predictors_partial_residuals.png"),
       combined_fig_residuals, width = 11, height = 9.5, dpi = 300, bg = "white")

# 5. SUPPLEMENTARY INFORMATION -------------------------------------------------

## 5.1. Model output table -----------------------------------------------------

# Create an empty list to store one summary per model
rows <- list()

# Loop over the models, summarise each, and stack the rows
for (this_id in model_specs$id) {
  
  fit <- readRDS(here("data", "models", "final",
                      paste0("bayes_richness_logratio_", this_id, "_skewnormal.rds")))
  
  rows[[this_id]] <- summarise_draws(fit, "mean", "sd",
                                     ~quantile2(.x, probs = c(0.025, 0.975)),
                                     "rhat", "ess_bulk") |>
    filter(grepl("^b_|^sdgp|^lscale|^cutzero|^cutone", variable)) |>
    mutate(id = this_id, parameter = sub("^b_", "", variable)) |>
    select(id, parameter, mean, sd, q2.5, q97.5, rhat, ess_bulk)
}

# Combine and round for presentation
richness_change_table <- bind_rows(rows) |>
  mutate(across(c(mean, sd, q2.5, q97.5), ~ round(.x, 3)),
         rhat     = round(rhat, 3),
         ess_bulk = round(ess_bulk))

# Inspect the table
print(richness_change_table, n = Inf)

# Save model outputs
write.csv(richness_change_table,
          here("figures", "SupplementaryTable_richness_change_model_estimates.csv"),
          row.names = FALSE)

# END OF SCRIPT ----------------------------------------------------------------