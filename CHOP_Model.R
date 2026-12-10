# CHOP-INTEND sequential therapy recovery model
#
# Fits an asymptotic recovery model with a sequence-specific plateau and a
# fixed rate constant, computes 95% intervals by parametric simulation from
# the fitted coefficient covariance matrix, compares the model against
# linear and quadratic baselines, and tests how much each source study
# drives the result by leaving one study out at a time.
#
# Run from the repository directory. Reads CHOP_Dataset.csv.

library(tidyverse)
library(minpack.lm)
library(MASS)


# ---- 1. Load and preprocess data --------------------------------------

chop <- read.csv("CHOP_Dataset.csv") %>%
  mutate(
    Treatment_Sequence   = factor(Treatment_Sequence),
    Change_Mean          = as.numeric(Change_Mean),
    Followup_Time_Months = as.numeric(Followup_Time_Months)
  ) %>%
  filter(
    !is.na(Change_Mean),
    !is.na(Followup_Time_Months),
    !is.na(Treatment_Sequence)
  )


# ---- 2. Sequence indicator variables ----------------------------------

add_indicators <- function(df) {
  df %>%
    mutate(
      I_Z_N = as.integer(Treatment_Sequence == "Z>N"),
      I_N_R = as.integer(Treatment_Sequence == "N>R"),
      I_N_Z = as.integer(Treatment_Sequence == "N>Z")
    )
}

chop <- add_indicators(chop)


# ---- 3. Inverse-variance weights --------------------------------------
# Used for the model comparison in section 9. The nonlinear fit below is
# unweighted.

chop <- chop %>%
  mutate(
    SE = Change_SD / sqrt(Sample_Size.N.),
    w  = 1 / (SE^2)
  )


# ---- 4. Fit the nonlinear model ---------------------------------------
# Delta(t) = A_sequence * (1 - exp(-k * t)), with k held fixed.

k_fixed <- 0.25

chop_model <- nlsLM(
  Change_Mean ~
    (A_ZN * I_Z_N +
       A_NR * I_N_R +
       A_NZ * I_N_Z) *
    (1 - exp(-k_fixed * Followup_Time_Months)),

  data = chop,

  start = list(
    A_ZN = 6,
    A_NR = 6,
    A_NZ = 6
  ),

  control = nls.lm.control(maxiter = 1000)
)

summary(chop_model)
coef(chop_model)


# ---- 5. Parametric simulation of the prediction interval --------------
# Draws parameter vectors from a multivariate normal centred at the fit,
# with the fitted covariance matrix, and propagates them through the model.
# This is a parametric simulation, not the delta method.

sim_predictions <- function(model, grid, k, n_sim = 5000, seed = 123) {

  set.seed(seed)

  theta <- mvrnorm(
    n     = n_sim,
    mu    = coef(model),
    Sigma = vcov(model)
  )

  amplitude <- cbind(grid$I_Z_N, grid$I_N_R, grid$I_N_Z) %*%
    t(theta[, c("A_ZN", "A_NR", "A_NZ")])

  amplitude * (1 - exp(-k * grid$Followup_Time_Months))
}


# ---- 6. Trajectory over the observed follow-up window -----------------

grid_observed <- expand.grid(
  Followup_Time_Months = seq(0, max(chop$Followup_Time_Months), length.out = 100),
  Treatment_Sequence   = levels(chop$Treatment_Sequence)
) %>%
  add_indicators()

sim_observed <- sim_predictions(chop_model, grid_observed, k_fixed)

grid_observed$fit   <- rowMeans(sim_observed)
grid_observed$lower <- apply(sim_observed, 1, quantile, probs = 0.025)
grid_observed$upper <- apply(sim_observed, 1, quantile, probs = 0.975)

p_observed <- ggplot(grid_observed, aes(
  x     = Followup_Time_Months,
  y     = fit,
  color = Treatment_Sequence,
  fill  = Treatment_Sequence
)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.30, color = NA) +
  geom_line(linewidth = 1.3) +
  labs(
    title    = "CHOP-INTEND Improvement by Treatment Sequence",
    subtitle = "Asymptotic nonlinear model with 95% intervals by parametric simulation",
    x        = "Follow-up Time (Months)",
    y        = "Change in CHOP-INTEND Score"
  ) +
  theme_minimal(base_size = 14)

print(p_observed)

ggsave(
  filename = "CHOP_model_95CI.png",
  plot     = p_observed,
  width    = 8,
  height   = 6,
  dpi      = 300
)


# ---- 7. Predictions at fixed timepoints -------------------------------

timepoints <- c(6, 12, 18, 24)

grid_timepoints <- expand.grid(
  Followup_Time_Months = timepoints,
  Treatment_Sequence   = levels(chop$Treatment_Sequence)
) %>%
  add_indicators()

grid_timepoints$fit <-
  (coef(chop_model)["A_ZN"] * grid_timepoints$I_Z_N +
     coef(chop_model)["A_NR"] * grid_timepoints$I_N_R +
     coef(chop_model)["A_NZ"] * grid_timepoints$I_N_Z) *
  (1 - exp(-k_fixed * grid_timepoints$Followup_Time_Months))

sim_timepoints <- sim_predictions(chop_model, grid_timepoints, k_fixed)

grid_timepoints$lower <- apply(sim_timepoints, 1, quantile, probs = 0.025)
grid_timepoints$upper <- apply(sim_timepoints, 1, quantile, probs = 0.975)

print(grid_timepoints)

write.csv(
  grid_timepoints[, c("Treatment_Sequence", "Followup_Time_Months",
                      "fit", "lower", "upper")],
  "CHOP_Timepoint_Predictions.csv",
  row.names = FALSE
)


# ---- 8. Time to a clinically meaningful change ------------------------
# Conservative definition: the first time the lower 95% bound reaches +4.

threshold_pos <-  4.0
threshold_neg <- -4.0

grid_24 <- expand.grid(
  Followup_Time_Months = seq(0, 24, length.out = 200),
  Treatment_Sequence   = levels(chop$Treatment_Sequence)
) %>%
  add_indicators()

sim_24 <- sim_predictions(chop_model, grid_24, k_fixed)

grid_24$fit   <- rowMeans(sim_24)
grid_24$lower <- apply(sim_24, 1, quantile, probs = 0.025)
grid_24$upper <- apply(sim_24, 1, quantile, probs = 0.975)

crossings <- grid_24 %>%
  group_by(Treatment_Sequence) %>%
  summarise(
    cross_time_lower = suppressWarnings(
      min(Followup_Time_Months[lower >= threshold_pos], na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  mutate(
    cross_time_lower = ifelse(is.infinite(cross_time_lower), NA, cross_time_lower),
    label            = ifelse(is.na(cross_time_lower), NA,
                              paste0(round(cross_time_lower, 1), " mo"))
  )

print(crossings)

y_top   <- max(grid_24$upper, na.rm = TRUE)
x_right <- max(grid_24$Followup_Time_Months, na.rm = TRUE)

crossings <- crossings %>%
  mutate(
    label_y = y_top - 1.2,
    label_x = cross_time_lower + 0.5
  )

p_crossing <- ggplot(grid_24, aes(
  x     = Followup_Time_Months,
  y     = fit,
  color = Treatment_Sequence,
  fill  = Treatment_Sequence
)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.25, color = NA) +
  geom_line(linewidth = 1.5) +

  geom_hline(yintercept = threshold_pos, linetype = "dashed", linewidth = 0.9) +
  geom_hline(yintercept = threshold_neg, linetype = "dashed", linewidth = 0.9) +

  geom_vline(
    data = crossings,
    aes(xintercept = cross_time_lower, color = Treatment_Sequence),
    linetype    = "dotted",
    linewidth   = 1.5,
    show.legend = FALSE,
    na.rm       = TRUE
  ) +

  geom_text(
    data = crossings,
    aes(x = label_x, y = label_y, label = label, color = Treatment_Sequence),
    angle       = 90,
    vjust       = -0.2,
    size        = 5.5,
    fontface    = "bold",
    show.legend = FALSE,
    na.rm       = TRUE
  ) +

  annotate(
    "text",
    x = x_right - 0.4, y = threshold_pos + 0.65,
    label = "Clinically meaningful (+4)",
    fontface = "bold", size = 4, hjust = 1
  ) +
  annotate(
    "text",
    x = x_right - 0.4, y = threshold_neg - 0.65,
    label = "Clinically meaningful (-4)",
    fontface = "bold", size = 4, hjust = 1
  ) +

  labs(
    title    = "CHOP-INTEND Improvement by Treatment Sequence",
    subtitle = "Shaded band = 95% uncertainty; dotted lines = time to reach +4",
    x        = "Months since treatment initiation",
    y        = "Predicted change in CHOP-INTEND",
    color    = NULL,
    fill     = NULL
  ) +

  theme_minimal(base_size = 18) +
  theme(
    plot.title    = element_text(face = "bold", size = 24, margin = margin(b = 2)),
    plot.subtitle = element_text(size = 16, margin = margin(b = 2)),

    legend.position      = c(0.60, 1.06),
    legend.direction     = "horizontal",
    legend.justification = c(0.5, 1),
    legend.text          = element_text(size = 14),

    plot.margin = margin(t = 6, r = 10, b = 8, l = 10)
  )

print(p_crossing)

ggsave("Fig_CHOP_TimeToPlus4.png", p_crossing,
       width = 16, height = 6.5, dpi = 300)


# ---- 9. Comparison against linear and quadratic baselines -------------
# All three models are constrained to pass through zero at t = 0 and are
# fitted with inverse-variance weights. Errors are in-sample.

weighted_rmse <- function(y, yhat, w) {
  sqrt(sum(w * (y - yhat)^2, na.rm = TRUE) / sum(w, na.rm = TRUE))
}

fit_linear <- lm(Change_Mean ~ 0 + Followup_Time_Months,
                 data = chop, weights = w)

fit_quadratic <- lm(Change_Mean ~ 0 + Followup_Time_Months + I(Followup_Time_Months^2),
                    data = chop, weights = w)

chop <- chop %>%
  mutate(
    pred_linear    = predict(fit_linear,    newdata = chop),
    pred_quadratic = predict(fit_quadratic, newdata = chop),
    pred_nonlinear = predict(chop_model,    newdata = chop)
  )

rmse_linear    <- weighted_rmse(chop$Change_Mean, chop$pred_linear,    chop$w)
rmse_quadratic <- weighted_rmse(chop$Change_Mean, chop$pred_quadratic, chop$w)
rmse_nonlinear <- weighted_rmse(chop$Change_Mean, chop$pred_nonlinear, chop$w)

model_levels <- c("Linear baseline", "Quadratic baseline", "Constrained nonlinear model")

rmse_table <- data.frame(
  Model         = model_levels,
  Weighted_RMSE = c(rmse_linear, rmse_quadratic, rmse_nonlinear)
) %>%
  mutate(
    Model     = factor(Model, levels = model_levels),
    Type      = ifelse(Model == "Constrained nonlinear model", "Model", "Baseline"),
    label_val = sprintf("%.3f", Weighted_RMSE)
  )

print(rmse_table)

write.csv(rmse_table, "CHOP_ModelComparison_RMSE_Table.csv", row.names = FALSE)

baseline_mean <- mean(c(rmse_linear, rmse_quadratic))
ratio         <- baseline_mean / rmse_nonlinear

ymax         <- max(rmse_table$Weighted_RMSE) * 1.22
col_model    <- "turquoise4"
col_baseline <- "gray80"

p_rmse <- ggplot(rmse_table, aes(x = Model, y = Weighted_RMSE, fill = Type)) +
  geom_col(width = 0.72) +

  geom_text(
    aes(label = label_val),
    vjust = -0.6, size = 6, fontface = "bold", color = "black"
  ) +

  scale_fill_manual(values = c("Baseline" = col_baseline, "Model" = col_model)) +

  annotate(
    "text",
    x = 3, y = rmse_nonlinear + 0.15,
    label = paste0("~ ", round(ratio, 1), "x lower error"),
    fontface = "bold", size = 5.6, color = col_model
  ) +

  labs(
    title    = "CHOP-INTEND: Model vs Baseline Comparison",
    subtitle = "Weighted RMSE on the fitted data, constrained nonlinear model vs standard baselines",
    x        = NULL,
    y        = "Weighted RMSE (lower is better)",
    fill     = NULL,
    caption  = "Weights: inverse-variance (w = 1/SE^2). All models constrained to Delta(0) = 0. Errors are in-sample."
  ) +

  coord_cartesian(ylim = c(0, ymax), clip = "off") +

  theme_minimal(base_size = 18) +
  theme(
    plot.title       = element_text(face = "bold", size = 26, margin = margin(b = 6)),
    plot.subtitle    = element_text(size = 15, margin = margin(b = 12)),
    axis.text.y      = element_text(size = 18),
    axis.title       = element_text(face = "bold", size = 18),
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    plot.margin      = margin(t = 10, r = 30, b = 10, l = 10),
    plot.caption     = element_text(size = 13, hjust = 0)
  )

print(p_rmse)

ggsave(
  filename = "Fig_CHOP_ModelComparison_RMSE.png",
  plot     = p_rmse,
  width    = 12,
  height   = 6,
  dpi      = 300
)


# ---- 10. Leave-one-study-out sensitivity ------------------------------
# Cohorts drawn from the same source study are not independent, so each
# source study is held out in turn rather than each cohort row. The model
# is refitted on the remaining studies using only the treatment sequences
# that still have data, and a sequence with no remaining cohorts is
# reported as NA rather than silently estimated from nothing.

par_map <- c("Z>N" = "A_ZN", "N>R" = "A_NR", "N>Z" = "A_NZ")
ind_map <- c("Z>N" = "I_Z_N", "N>R" = "I_N_R", "N>Z" = "I_N_Z")

fit_chop_subset <- function(d, k = k_fixed) {

  present <- names(par_map)[names(par_map) %in% as.character(d$Treatment_Sequence)]
  if (length(present) == 0) return(NULL)

  rhs <- paste(sprintf("%s * %s", par_map[present], ind_map[present]), collapse = " + ")

  form <- as.formula(sprintf(
    "Change_Mean ~ (%s) * (1 - exp(-%s * Followup_Time_Months))",
    rhs, format(k, digits = 15)
  ))

  start <- as.list(setNames(rep(6, length(present)), par_map[present]))

  fit <- try(
    nlsLM(form, data = d, start = start,
          control = nls.lm.control(maxiter = 1000)),
    silent = TRUE
  )

  if (inherits(fit, "try-error")) NULL else fit
}

summarise_chop_fit <- function(fit, label, n_rows) {

  co <- if (is.null(fit)) numeric(0) else coef(fit)

  get <- function(nm) if (nm %in% names(co)) unname(co[[nm]]) else NA_real_

  plateau <- c(`Z>N` = get("A_ZN"), `N>R` = get("A_NR"), `N>Z` = get("A_NZ"))

  data.frame(
    Held_out_study = label,
    n_cohorts      = n_rows,
    Sequence       = names(plateau),
    Plateau_A      = as.numeric(plateau),
    Change_at_24mo = as.numeric(plateau) * (1 - exp(-k_fixed * 24)),
    row.names      = NULL
  )
}

loco_chop <- bind_rows(
  summarise_chop_fit(chop_model, "none (full fit)", nrow(chop)),
  lapply(sort(unique(chop$Study_ID)), function(s) {
    d <- chop %>% filter(Study_ID != s)
    summarise_chop_fit(fit_chop_subset(d), s, nrow(d))
  }) %>% bind_rows()
)

print(loco_chop)

write.csv(loco_chop, "CHOP_LeaveOneStudyOut.csv", row.names = FALSE)

# How far each held-out study moves the 24-month prediction, relative to
# the full fit. NA means that sequence had no cohorts left to estimate it.

full_24 <- loco_chop %>%
  filter(Held_out_study == "none (full fit)") %>%
  dplyr::select(Sequence, Full_24mo = Change_at_24mo)

loco_chop_shift <- loco_chop %>%
  filter(Held_out_study != "none (full fit)") %>%
  left_join(full_24, by = "Sequence") %>%
  mutate(Shift_24mo = Change_at_24mo - Full_24mo)

print(loco_chop_shift)

write.csv(loco_chop_shift, "CHOP_LeaveOneStudyOut_Shifts.csv", row.names = FALSE)

p_loco <- ggplot(
  loco_chop_shift %>% filter(!is.na(Change_at_24mo)),
  aes(x = Held_out_study, y = Change_at_24mo, fill = Sequence)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(
    data = full_24,
    aes(yintercept = Full_24mo, color = Sequence),
    linetype = "dashed", linewidth = 0.8, show.legend = FALSE
  ) +
  labs(
    title    = "CHOP-INTEND: leave-one-study-out sensitivity",
    subtitle = "Predicted 24-month change when each source study is withheld; dashed lines are the full fit",
    x        = "Study withheld",
    y        = "Predicted change at 24 months",
    fill     = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

print(p_loco)

ggsave("Fig_CHOP_LeaveOneStudyOut.png", p_loco,
       width = 10, height = 6, dpi = 300)
