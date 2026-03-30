library(foreach)
library(tidyverse)
library(doParallel)
library(doRNG)
library(MASS)
library(randomForest)
library(hdm)
library(patchwork)
library(xtable)

setwd("//Users/jneske/R files/")

source("1_try/function_DGP_1_homoskedastic.R")
source("1_try/function_DGP_2_heteroskedastic.R")
source("1_try/function_DGP_3_nonlinear.R")
#source("1_try/function_DGP_4_kang_schafer.R")
source("1_try/function_DML_lasso.R")
source("1_try/function_DML_ridge.R")
source("1_try/function_DML_rf.R")
source("1_try/function_DML_lm.R")
source("1_try/function_PDS.R")
#source("1_try/function_PDS_cv.R")
source("1_try/function_run_simulation.R")

# parallel processing cores
registerDoParallel(2)

NSIM <- 50
N_SPLITS <- 1
K_FOLDS <- 5
ALPHA_TRUE <- 1

# DGP - note: RF is only called at nonlin
dgp_fn <- generate_data_hom
dgp_fn <- generate_data_het
dgp_fn <- generate_data_nonlin

nobs <- 100
n_X_c <- 4
n_X_0 <- 0
n_X_d <- 0
n_X_y <- 0
R2_y <- 0.5
R2_d <- 0.5
rho <- 0.5
calibrate_R2 <- TRUE
c_d <- 0.5 # gets overwritten by calibrated value when calibrate_R2 is TRUE
c_y <- 0.5
a <- 1
epsilon_m <- 0.5
epsilon_y <- 0.5

# ============================================================================
# Run simulation
# ============================================================================

time_start <- proc.time()

sim <- run_simulation(
  nobs  = nobs,
  n_X_c = n_X_c,
  n_X_d = n_X_d,
  n_X_y = n_X_y,
  n_X_0 = n_X_0,
  R2_y = R2_y,
  R2_d = R2_d,
  rho = rho,
  a = a,
  epsilon_m = epsilon_m, epsilon_y = epsilon_y,
  dgp_fn = dgp_fn,
  calibrate_R2 = calibrate_R2,
  c_d = c_d, c_y = c_y,
  run_rf = identical(dgp_fn, generate_data_nonlin)
)

stopImplicitCluster()

# ============================================================================
# Visualization
# ============================================================================

res_df  <- sim$raw
summary <- sim$summary

methods     <- c("OLS-HC3", "OLS-Classical", "DML-Lasso", "DML-Ridge", "DML-RF", "DML-lm", "PDS")
method_cols <- c("beta_ols", "beta_ols", "beta_dml_lasso", "beta_dml_ridge", "beta_dml_rf", "beta_dml_lm", "beta_pds")
se_cols     <- c("se_ols",   "se_ols_classical", "se_dml_lasso", "se_dml_ridge", "se_dml_rf", "se_dml_lm", "se_pds")

method_colors <- c(
  "OLS-HC3" = "dodgerblue3",
  "OLS-Classical" = "dodgerblue1",
  "DML-Lasso" = "violetred2",
  "DML-Ridge" = "darkorchid2",
  "DML-RF" = "chocolate2",
  "DML-lm" = "tan3",
  "PDS" = "seagreen3"
)

# coverage
p_coverage <- ggplot(summary, aes(x = estimator, y = coverage, fill = estimator)) +
  geom_col() +
  geom_hline(yintercept = 0.95, linetype = 2, color = "red", linewidth = 1) +
  geom_text(aes(label = sprintf("%.3f", coverage)), vjust = -0.5, size = 2.5) +
  scale_x_discrete(limits = methods) +
  scale_fill_manual(values = method_colors, drop = FALSE)+
  ylim(0, 1.1) +
  labs(title = "Coverage", x = NULL, y = NULL) +
  theme_linedraw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))

# bias
bias_data <- data.frame(
  estimator = factor(rep(methods, each = nrow(res_df)), levels = methods),
  bias = c(lapply(method_cols, function(col) res_df[[col]] - ALPHA_TRUE)) |> unlist()
)

p_bias <- ggplot(bias_data, aes(x = estimator, y = bias, fill = estimator)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = 2, color = "red", linewidth = 1) +
  labs(title = "Bias", x = NULL, y = NULL) +
  scale_fill_manual(values = method_colors, drop = FALSE)+
  theme_linedraw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))

# SE
se_data <- data.frame(
  estimator = factor(rep(methods, each = nrow(res_df)), levels = methods),
  SE        = c(lapply(se_cols, function(col) res_df[[col]])) |> unlist()
)

p_se <- ggplot(se_data, aes(x = estimator, y = SE, fill = estimator)) +
  geom_boxplot() +
  labs(title = "SE", x = NULL, y = NULL) +
  theme_linedraw() +
  coord_cartesian(ylim = c(0, 3)) +
  scale_fill_manual(values = method_colors, drop = FALSE) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))

# combine graphs
graph <- (p_coverage + p_bias + p_se) +
  plot_annotation(
    title    = "Coverage Overview",
    subtitle = paste0("nsim = ", NSIM,
                      "; p_c = ", n_X_c,
                      "; p_0 = ", n_X_0
                      ),
    theme = theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
                  plot.subtitle = element_text(hjust = 0.5))
  )

print(graph)

latex_table <- sim$summary %>%
  select(-rmse, -reject, -power)

print(xtable(latex_table, digits = 4), include.rownames = FALSE)
print(sim$summary)
cat("\nR² diagnostics (means across draws):\n")
print(sim$r2)

elapsed <- proc.time() - time_start
cat(sprintf("----- time elapsed %dm %ds -----\n",
            as.integer(elapsed["elapsed"] %/% 60), as.integer(elapsed["elapsed"] %% 60)))
