# HFMSE sequential therapy recovery model
#
# Fits an inverse-variance weighted asymptotic recovery model in which the
# plateau depends on treatment sequence and on baseline score, computes 95%
# intervals by resampling cohorts and refitting, compares the model against
# linear and quadratic baselines, and tests how much each source study
# drives the result by leaving one study out at a time.
#
# Run from the repository directory. Reads HFMSE_Dataset.csv.
#
# Note on runtime: the baseline-threshold searches in section 7 refit the
# model up to n_boot times for every candidate baseline value, so they can
# take a long time. Reduce n_boot or coarsen baseline_grid when iterating.

library(minpack.lm)
library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)


# ---- 1. Load and preprocess data --------------------------------------

hfmse <- read.csv("HFMSE_Dataset.csv") %>%
  rename(
    Time      = Followup_Time_Months,
    Change    = Change_Mean,
    Baseline  = Baseline_Mean,
    Sequence  = Treatment_Sequence,
    SD_Change = Change_SD,
    N         = Sample_Size.N.
  ) %>%
  filter(!is.na(Time), !is.na(Change), !is.na(SD_Change), !is.na(N)) %>%
  group_by(Sequence) %>%
  filter(n() >= 2) %>%
  ungroup() %>%
  mutate(
    A_N_R = as.integer(Sequence == "N>R"),
    A_Z_R = as.integer(Sequence == "Z>R"),
    SE    = SD_Change / sqrt(N),
    w     = 1 / (SE^2)
  )


# ---- 2. Fit the weighted nonlinear model ------------------------------
# Delta(t) = (A_sequence + b * Baseline) * (1 - exp(-k * t)),
# constrained so that Delta(0) = 0.

model_formula <- Change ~
  ((A_N * A_N_R + A_Z * A_Z_R) + b * Baseline) * (1 - exp(-k * Time))

asym_model <- nlsLM(
  model_formula,

  data    = hfmse,
  weights = w,

  start = list(
    A_N = -3,
    A_Z =  5,
    b   =  0.02,
    k   =  0.15
  ),

  control = nls.lm.control(maxiter = 1000)
)

summary(asym_model)
coef(asym_model)


# ---- 3. Bootstrap helper ----------------------------------------------
# Resamples cohort rows with replacement, recomputes inverse-variance
# weights, refits, and predicts onto the supplied grid. Returns a matrix
# with one column per successful bootstrap replicate.

boot_predictions <- function(grid, n_boot = 1000, maxiter = 500) {

  out <- matrix(NA_real_, nrow = nrow(grid), ncol = n_boot)

  for (i in seq_len(n_boot)) {

    boot_data <- hfmse[sample(seq_len(nrow(hfmse)), replace = TRUE), ] %>%
      mutate(
        SE = SD_Change / sqrt(N),
        w  = 1 / (SE^2)
      )

    boot_fit <- try(
      nlsLM(
        model_formula,
        data    = boot_data,
        weights = w,
        start   = coef(asym_model),
        control = nls.lm.control(maxiter = maxiter)
      ),
      silent = TRUE
    )

    if (!inherits(boot_fit, "try-error")) {
      out[, i] <- predict(boot_fit, grid)
    }
  }

  out
}

add_indicators <- function(df) {
  df %>%
    mutate(
      A_N_R = as.integer(Sequence == "N>R"),
      A_Z_R = as.integer(Sequence == "Z>R")
    )
}

n_boot <- 1000


# ---- 4. Trajectory at a fixed baseline --------------------------------

newdat <- expand.grid(
  Time     = seq(0, max(hfmse$Time), length.out = 100),
  Sequence = c("N>R", "Z>R"),
  Baseline = 6.6
) %>%
  add_indicators()

newdat$fit <- predict(asym_model, newdat)

set.seed(123)
boot_traj <- boot_predictions(newdat, n_boot = n_boot)

newdat$lower <- apply(boot_traj, 1, quantile, probs = 0.025, na.rm = TRUE)
newdat$upper <- apply(boot_traj, 1, quantile, probs = 0.975, na.rm = TRUE)

p_traj <- ggplot(newdat, aes(Time, fit, color = Sequence, fill = Sequence)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.25, color = NA) +
  geom_line(linewidth = 1.3) +
  labs(
    title    = "Nonlinear Prediction of HFMSE Change Over Time",
    subtitle = "Inverse-variance weighted model with bootstrap uncertainty",
    x        = "Months Since Treatment Initiation",
    y        = "Predicted Change in HFMSE"
  ) +
  theme_minimal()

print(p_traj)


# ---- 5. Predictions at fixed timepoints -------------------------------

baseline_fixed <- median(hfmse$Baseline, na.rm = TRUE)
timepoints     <- c(6, 12, 18, 24)

step2_grid <- expand.grid(
  Time     = timepoints,
  Sequence = c("N>R", "Z>R"),
  Baseline = baseline_fixed
) %>%
  add_indicators()

step2_grid$fit <- predict(asym_model, step2_grid)

set.seed(123)
boot_step2 <- boot_predictions(step2_grid, n_boot = n_boot)

step2_grid$lower <- apply(boot_step2, 1, quantile, probs = 0.025, na.rm = TRUE)
step2_grid$upper <- apply(boot_step2, 1, quantile, probs = 0.975, na.rm = TRUE)

print(step2_grid)

write.csv(
  step2_grid[, c("Sequence", "Time", "Baseline", "fit", "lower", "upper")],
  "HFMSE_Timepoint_Predictions.csv",
  row.names = FALSE
)


# ---- 6. Time to a clinically meaningful change, Z>R -------------------
# Conservative definition: the first time the lower 95% bound reaches +3.

baseline_val <- 15.1

grid_ZR <- data.frame(
  Time     = seq(0, 24, by = 0.01),
  Sequence = "Z>R",
  Baseline = baseline_val
) %>%
  add_indicators()

grid_ZR$fit <- predict(asym_model, grid_ZR)

boot_ZR <- boot_predictions(grid_ZR, n_boot = n_boot)

grid_ZR$lower <- apply(boot_ZR, 1, quantile, probs = 0.025, na.rm = TRUE)

cross_time_ZR <- min(grid_ZR$Time[grid_ZR$lower >= 3.0], na.rm = TRUE)
cross_time_ZR


# ---- 7. Baseline thresholds -------------------------------------------
# 7a. Lowest baseline at which Z>R reaches +3 within 12 months.
# 7b. Lowest baseline at which N>R never falls below -3 within 24 months.
# Both searches stop at the first baseline value that satisfies the
# condition. See the runtime note at the top of the file.

baseline_grid <- seq(0, 40, by = 0.1)

min_baseline <- NA
for (b0 in baseline_grid) {

  search_grid <- data.frame(
    Time     = seq(0, 12, by = 0.05),
    Sequence = "Z>R",
    Baseline = b0
  ) %>%
    add_indicators()

  lower_ci <- apply(
    boot_predictions(search_grid, n_boot = n_boot, maxiter = 300),
    1, quantile, probs = 0.025, na.rm = TRUE
  )

  if (any(lower_ci >= 3.0, na.rm = TRUE)) {
    min_baseline <- b0
    break
  }
}
min_baseline

min_baseline_safe <- NA
for (b0 in baseline_grid) {

  search_grid <- data.frame(
    Time     = seq(0, 24, by = 0.05),
    Sequence = "N>R",
    Baseline = b0
  ) %>%
    add_indicators()

  lower_ci <- apply(
    boot_predictions(search_grid, n_boot = n_boot, maxiter = 300),
    1, quantile, probs = 0.025, na.rm = TRUE
  )

  if (all(lower_ci > -3.0, na.rm = TRUE)) {
    min_baseline_safe <- b0
    break
  }
}
min_baseline_safe


# ---- 8. Model schematic figure ----------------------------------------
# Illustrative curves showing how the two terms move the trajectory.
# Parameters here are chosen to display the shape and are not fitted.

USE_COLOR <- TRUE

col_base_dark  <- "#1f77b4"
col_base_light <- "#9ecae1"
col_seq_dark   <- "#2ca02c"
col_seq_light  <- "#98df8a"
col_black      <- "black"

k_demo  <- 0.20
A_high  <- 7.0
A_low   <- 3.5
b_demo  <- 0.06
B_low   <- 10
B_highB <- 25

tgrid <- seq(0, 24, by = 0.1)

curve_fun      <- function(t, A, k) A * (1 - exp(-k * t))
curve_fun_base <- function(t, A, b, Baseline, k) (A + b * Baseline) * (1 - exp(-k * t))

left_df <- data.frame(t = tgrid, y = curve_fun(tgrid, A = A_high, k = k_demo))

t_half <- log(2) / k_demo
y_half <- curve_fun(t_half, A_high, k_demo)

panel_baseline <- "Baseline shifts magnitude (via b*Baseline)"
panel_sequence <- "Sequence shifts magnitude (via A)"

right_base <- bind_rows(
  data.frame(
    t    = tgrid,
    y    = curve_fun_base(tgrid, A = A_low, b = b_demo, Baseline = B_low, k = k_demo),
    line = paste0("Lower baseline (", B_low, ")")
  ),
  data.frame(
    t    = tgrid,
    y    = curve_fun_base(tgrid, A = A_low, b = b_demo, Baseline = B_highB, k = k_demo),
    line = paste0("Higher baseline (", B_highB, ")")
  )
) %>%
  mutate(Panel = panel_baseline)

right_seq <- bind_rows(
  data.frame(t = tgrid, y = curve_fun(tgrid, A = A_high, k = k_demo), line = "Higher asymptote"),
  data.frame(t = tgrid, y = curve_fun(tgrid, A = A_low,  k = k_demo), line = "Lower asymptote")
) %>%
  mutate(Panel = panel_sequence)

right_all <- bind_rows(right_base, right_seq) %>%
  mutate(
    lt = case_when(
      Panel == panel_baseline & grepl("^Higher baseline", line) ~ "dashed",
      Panel == panel_baseline                                   ~ "solid",
      Panel == panel_sequence & line == "Higher asymptote"      ~ "dashed",
      TRUE                                                      ~ "solid"
    ),
    col = case_when(
      !USE_COLOR                                                ~ col_black,
      Panel == panel_baseline & grepl("^Higher baseline", line) ~ col_base_dark,
      Panel == panel_baseline                                   ~ col_base_light,
      Panel == panel_sequence & line == "Higher asymptote"      ~ col_seq_dark,
      TRUE                                                      ~ col_seq_light
    )
  )

p_left <- ggplot(left_df, aes(t, y)) +
  geom_line(linewidth = 1.8, color = "black") +
  geom_hline(yintercept = A_high, linetype = "dashed", linewidth = 0.95) +
  geom_vline(xintercept = t_half, linetype = "dotted", linewidth = 0.95) +
  geom_point(aes(x = t_half, y = y_half), size = 2.8) +

  annotate("text",
           x = 6.8, y = A_high + 0.45,
           label = "Asymptote (A)",
           fontface = "bold", size = 5, hjust = 0) +

  annotate("text",
           x = t_half + 0.45, y = 3.40,
           label = paste0("Half-time = ln(2)/k\n= ", round(t_half, 1), " mo"),
           fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +

  annotate("label",
           x = 0.75, y = 0.2,
           label = "Delta(0) = 0",
           fontface = "bold", size = 4.6, hjust = 0,
           label.size = 0, fill = "white",
           label.padding = unit(0.15, "lines")) +
  annotate("label",
           x = 0.75, y = -0.55,
           label = "Asymptotic recovery",
           size = 4.2, hjust = 0,
           label.size = 0, fill = "white",
           label.padding = unit(0.12, "lines")) +

  labs(
    title = "Model shape",
    x     = "Months since initiation",
    y     = "Predicted change"
  ) +
  coord_cartesian(ylim = c(-1.25, A_high + 1.4)) +
  theme_minimal(base_size = 16) +
  theme(
    plot.title  = element_text(face = "bold", size = 18, margin = margin(b = 6)),
    axis.title  = element_text(face = "bold", size = 14),
    plot.margin = margin(t = 6, r = 10, b = 10, l = 10)
  )

x_lab <- 23.1

label_df <- bind_rows(
  data.frame(
    Panel = panel_baseline, x = x_lab,
    y   = curve_fun_base(x_lab, A_low, b_demo, B_highB, k_demo) + 0.75,
    lab = paste0("Higher baseline (", B_highB, ")")
  ),
  data.frame(
    Panel = panel_baseline, x = x_lab,
    y   = curve_fun_base(x_lab, A_low, b_demo, B_low, k_demo) - 0.85,
    lab = paste0("Lower baseline (", B_low, ")")
  ),
  data.frame(
    Panel = panel_sequence, x = x_lab,
    y   = curve_fun(x_lab, A_high, k_demo) + 0.80,
    lab = "Higher asymptote"
  ),
  data.frame(
    Panel = panel_sequence, x = x_lab,
    y   = curve_fun(x_lab, A_low, k_demo) - 1.15,
    lab = "Lower asymptote"
  )
)

p_right <- ggplot(right_all, aes(t, y)) +
  geom_line(aes(linetype = lt, color = col), linewidth = 1.6) +
  scale_linetype_identity() +
  scale_color_identity() +
  facet_wrap(~Panel, ncol = 1, scales = "free_y") +

  geom_text(
    data = data.frame(
      Panel = c(panel_baseline, panel_sequence),
      x = 0.6, y = c(Inf, Inf),
      lab = "Same k (rate)"
    ),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE,
    vjust = 1.2, hjust = 0, fontface = "bold", size = 4.4
  ) +

  geom_label(
    data = label_df,
    aes(x = x, y = y, label = lab),
    inherit.aes   = FALSE,
    fontface      = "bold",
    size          = 4.2,
    hjust         = 1,
    label.size    = 0,
    label.padding = unit(0.28, "lines"),
    fill          = "white"
  ) +

  labs(
    title = "How the model separates effects",
    x     = "Months since initiation",
    y     = "Predicted change"
  ) +
  coord_cartesian(xlim = c(0, 24), clip = "off") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title      = element_text(face = "bold", size = 18, margin = margin(b = 6)),
    axis.title      = element_text(face = "bold", size = 14),
    strip.text      = element_text(face = "bold", size = 15),
    legend.position = "none",
    panel.spacing   = unit(1.0, "lines"),
    plot.margin     = margin(t = 6, r = 40, b = 10, l = 10)
  )

g_left  <- ggplotGrob(p_left)
g_right <- ggplotGrob(p_right)

out_file <- "Fig_HFMSE_Model_Schematic.png"
png(out_file, width = 2200, height = 1100, res = 200)

grid.newpage()

lay <- grid.layout(
  nrow    = 2, ncol = 2,
  heights = unit(c(0.18, 0.82), "npc"),
  widths  = unit(c(1, 1.08), "null")
)
pushViewport(viewport(layout = lay))

pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2))
grid.text(
  expression(Delta(t) == ((A[seq]) + b %.% Baseline) * (1 - e^{-k * t})),
  gp = gpar(fontface = "bold", fontsize = 22)
)
popViewport()

pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
grid.draw(g_left)
popViewport()

pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
grid.draw(g_right)
popViewport()

dev.off()

message("Saved: ", out_file)


# ---- 9. External validation against individual patients ---------------
# Patient trajectories transcribed from a published report, compared
# against the model prediction at each patient's baseline score.

ext_patients <- tibble::tribble(
  ~Patient,    ~Baseline, ~Time, ~ObsChange,
  "Patient 1", 25,         0,     0,
  "Patient 1", 25,        11,     7,
  "Patient 1", 25,        24,     7,

  "Patient 2", 19,         0,     0,
  "Patient 2", 19,        13,     2,
  "Patient 2", 19,        24,    11,

  "Patient 3", 15,         0,     0,
  "Patient 3", 15,        10,     4,
  "Patient 3", 15,        17,     3
)

ext_grid <- ext_patients %>%
  distinct(Patient, Baseline) %>%
  crossing(Time = seq(0, 24, length.out = 220)) %>%
  mutate(Sequence = "Z>R") %>%
  add_indicators()

ext_grid$fit <- predict(asym_model, newdata = ext_grid)

set.seed(123)
boot_ext <- boot_predictions(ext_grid, n_boot = n_boot)

ext_grid$lower <- apply(boot_ext, 1, quantile, probs = 0.025, na.rm = TRUE)
ext_grid$upper <- apply(boot_ext, 1, quantile, probs = 0.975, na.rm = TRUE)

patient_cols <- c(
  "Patient 1" = "#F8766D",
  "Patient 2" = "#00BA38",
  "Patient 3" = "#619CFF"
)

p_external <- ggplot() +

  geom_ribbon(
    data = ext_grid,
    aes(x = Time, ymin = lower, ymax = upper, fill = Patient),
    alpha = 0.18, color = NA
  ) +

  geom_line(
    data = ext_grid,
    aes(x = Time, y = fit, color = Patient),
    linewidth = 1.7, linetype = "solid"
  ) +

  geom_line(
    data = ext_patients,
    aes(x = Time, y = ObsChange, color = Patient, group = Patient),
    linewidth = 1.5, linetype = "dashed", alpha = 0.45
  ) +

  geom_point(
    data = ext_patients,
    aes(x = Time, y = ObsChange, color = Patient),
    size = 3.4
  ) +

  geom_hline(yintercept = 3, linetype = "dashed", linewidth = 0.9) +
  annotate(
    "text",
    x = 17.5, y = 3.55,
    label = "Clinically meaningful (+3)",
    fontface = "bold", size = 4.4, hjust = 0
  ) +

  labs(
    title    = "External Comparison (Z>R): Patient Trajectories vs Model",
    subtitle = "Solid = model prediction with 95% band; dashed = three patients from a published report",
    x        = "Months since treatment initiation",
    y        = "Change in HFMSE",
    color    = NULL,
    fill     = NULL
  ) +

  scale_color_manual(values = patient_cols) +
  scale_fill_manual(values = patient_cols) +

  coord_cartesian(xlim = c(-0.5, 24.5)) +

  theme_minimal(base_size = 18) +
  theme(
    plot.title.position = "plot",
    plot.title          = element_text(face = "bold", size = 20, margin = margin(b = 3), hjust = 0.5),
    plot.subtitle       = element_text(size = 12, margin = margin(b = 8), hjust = 0.5),
    legend.position     = "top",
    legend.direction    = "horizontal",
    legend.text         = element_text(size = 15),
    panel.grid.minor    = element_line(linewidth = 0.4),
    plot.margin         = margin(t = 10, r = 18, b = 10, l = 12)
  )

print(p_external)

ggsave(
  filename = "Fig_HFMSE_ExternalValidation_ZR.png",
  plot     = p_external,
  width    = 8.5,
  height   = 6.8,
  dpi      = 300
)


# ---- 10. Comparison against linear and quadratic baselines ------------
# All three models are constrained to pass through zero at t = 0 and are
# fitted with the same inverse-variance weights. Errors are in-sample.

weighted_rmse <- function(y, yhat, w) {
  sqrt(sum(w * (y - yhat)^2, na.rm = TRUE) / sum(w, na.rm = TRUE))
}

fit_linear    <- lm(Change ~ 0 + Time, data = hfmse, weights = w)
fit_quadratic <- lm(Change ~ 0 + Time + I(Time^2), data = hfmse, weights = w)

hfmse <- hfmse %>%
  mutate(
    pred_linear    = predict(fit_linear,    newdata = hfmse),
    pred_quadratic = predict(fit_quadratic, newdata = hfmse),
    pred_nonlinear = predict(asym_model,    newdata = hfmse)
  )

rmse_linear    <- weighted_rmse(hfmse$Change, hfmse$pred_linear,    hfmse$w)
rmse_quadratic <- weighted_rmse(hfmse$Change, hfmse$pred_quadratic, hfmse$w)
rmse_nonlinear <- weighted_rmse(hfmse$Change, hfmse$pred_nonlinear, hfmse$w)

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

write.csv(rmse_table, "HFMSE_ModelComparison_RMSE_Table.csv", row.names = FALSE)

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
    x = 3, y = rmse_nonlinear + 0.35,
    label = paste0("~ ", round(ratio, 1), "x lower error"),
    fontface = "bold", size = 5.6, color = col_model
  ) +

  labs(
    title    = "HFMSE: Model vs Baseline Comparison",
    subtitle = "Weighted RMSE on the fitted data, constrained nonlinear model vs standard baselines",
    x        = NULL,
    y        = "Weighted RMSE (lower is better)",
    fill     = NULL,
    caption  = "Weights: SE = SD/sqrt(N); w = 1/SE^2. All models constrained to Delta(0) = 0. Errors are in-sample."
  ) +

  coord_cartesian(ylim = c(0, ymax), clip = "off") +

  theme_minimal(base_size = 18) +
  theme(
    plot.title       = element_text(face = "bold", size = 26, margin = margin(b = 6)),
    plot.subtitle    = element_text(size = 15, margin = margin(b = 12)),
    axis.text.x      = element_text(size = 14),
    axis.text.y      = element_text(size = 18),
    axis.title       = element_text(face = "bold", size = 18),
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    plot.margin      = margin(t = 10, r = 30, b = 10, l = 10),
    plot.caption     = element_text(size = 13, hjust = 0)
  )

print(p_rmse)

ggsave(
  filename = "Fig_HFMSE_ModelComparison_RMSE.png",
  plot     = p_rmse,
  width    = 12,
  height   = 6,
  dpi      = 300
)


# ---- 11. Leave-one-study-out sensitivity ------------------------------
# Cohorts drawn from the same source study are not independent, so each
# source study is held out in turn rather than each cohort row. The model
# is refitted on the remaining studies using only the treatment sequences
# that still have data. A sequence with no remaining cohorts is reported
# as NA rather than silently estimated from nothing, which is the point of
# the analysis: it shows which conclusions depend on a single study.

fit_hfmse_subset <- function(d) {

  present <- c("N>R", "Z>R")[c("N>R", "Z>R") %in% as.character(d$Sequence)]
  if (length(present) == 0) return(NULL)

  seq_terms <- c("N>R" = "A_N * A_N_R", "Z>R" = "A_Z * A_Z_R")[present]

  form <- as.formula(sprintf(
    "Change ~ (%s) * (1 - exp(-k * Time))",
    paste(c(seq_terms, "b * Baseline"), collapse = " + ")
  ))

  start <- list()
  if ("N>R" %in% present) start$A_N <- -3
  if ("Z>R" %in% present) start$A_Z <-  5
  start$b <- 0.02
  start$k <- 0.15

  fit <- try(
    nlsLM(form, data = d, weights = w, start = start,
          control = nls.lm.control(maxiter = 1000)),
    silent = TRUE
  )

  if (inherits(fit, "try-error")) NULL else fit
}

summarise_hfmse_fit <- function(fit, label, n_rows, baseline = baseline_fixed) {

  co <- if (is.null(fit)) numeric(0) else coef(fit)

  get <- function(nm) if (nm %in% names(co)) unname(co[[nm]]) else NA_real_

  A_N <- get("A_N")
  A_Z <- get("A_Z")
  b   <- get("b")
  k   <- get("k")

  change_24 <- function(A) (A + b * baseline) * (1 - exp(-k * 24))

  data.frame(
    Held_out_study = label,
    n_cohorts      = n_rows,
    Sequence       = c("N>R", "Z>R"),
    Plateau_A      = c(A_N, A_Z),
    b              = b,
    k              = k,
    Change_at_24mo = c(change_24(A_N), change_24(A_Z)),
    row.names      = NULL
  )
}

loco_hfmse <- bind_rows(
  summarise_hfmse_fit(asym_model, "none (full fit)", nrow(hfmse)),
  lapply(sort(unique(hfmse$Study_ID)), function(s) {
    d <- hfmse %>% filter(Study_ID != s)
    summarise_hfmse_fit(fit_hfmse_subset(d), s, nrow(d))
  }) %>% bind_rows()
)

print(loco_hfmse)

write.csv(loco_hfmse, "HFMSE_LeaveOneStudyOut.csv", row.names = FALSE)

full_24_hfmse <- loco_hfmse %>%
  filter(Held_out_study == "none (full fit)") %>%
  dplyr::select(Sequence, Full_24mo = Change_at_24mo)

loco_hfmse_shift <- loco_hfmse %>%
  filter(Held_out_study != "none (full fit)") %>%
  left_join(full_24_hfmse, by = "Sequence") %>%
  mutate(Shift_24mo = Change_at_24mo - Full_24mo)

print(loco_hfmse_shift)

write.csv(loco_hfmse_shift, "HFMSE_LeaveOneStudyOut_Shifts.csv", row.names = FALSE)

p_loco <- ggplot(
  loco_hfmse_shift %>% filter(!is.na(Change_at_24mo)),
  aes(x = Held_out_study, y = Change_at_24mo, fill = Sequence)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(
    data = full_24_hfmse,
    aes(yintercept = Full_24mo, color = Sequence),
    linetype = "dashed", linewidth = 0.8, show.legend = FALSE
  ) +
  labs(
    title    = "HFMSE: leave-one-study-out sensitivity",
    subtitle = paste0(
      "Predicted 24-month change at baseline ", round(baseline_fixed, 1),
      " when each source study is withheld; dashed lines are the full fit"
    ),
    x    = "Study withheld",
    y    = "Predicted change at 24 months",
    fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

print(p_loco)

ggsave("Fig_HFMSE_LeaveOneStudyOut.png", p_loco,
       width = 10, height = 6, dpi = 300)
