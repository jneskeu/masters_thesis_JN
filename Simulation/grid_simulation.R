# GRID RUNNER

# script will create a new subfolder (distinct name through timestamp) for results
work_dir <- "//Users/jneske/R files/"
setwd(work_dir)
subdir <- file.path(work_dir, "1_try")
results_path <- file.path(work_dir, paste0("results/", format(Sys.time(),"%Y_%m_%d_%H-%M-%S")))
dir.create(results_path,recursive = TRUE)

# MAIN PARAMETERS
nsim <- 5000 # setting used for thesis results was 5000 sims
ncores <- 22 # final run was on 22 cores, took about a day with nsim=5k on a 2023 mac studio

# please note: even though nsim is used throughout the grid, there is 
# one cell (nsim robustness) that has a hard-coded nsim of 2.5k, 5k and 10k.
# as that one is unholy slow at any nsim set here, please consider adapting it in line 158 for a test run

library(foreach)
library(doParallel)
library(doRNG)
library(MASS)
library(tidyverse)
library(hdm)
library(glmnet)
library(randomForest)
library(sandwich)
library(lmtest)
select <- dplyr::select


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

dgp_functions <- list(hom = generate_data_hom, het = generate_data_het,
                      nonlin = generate_data_nonlin)

registerDoParallel(ncores)

# DML hyperparameters and true effect
n_splits   <- 1
k_folds    <- 5
alpha_true <- 1


# pull DGP into run_simulation
run_scenario <- function(nobs, n_X_c, n_X_d, n_X_y, n_X_0,
                         R2_y, R2_d, rho, a, dgp = "hom", calibrate_R2 = TRUE,
                         c_d = NULL, c_y = NULL, nsim,n_splits, K = k_folds,
                         alpha_true, rng_seed = 123, ...) {
  dgp_fn <- dgp_functions[[dgp]]
  run_simulation(nobs = nobs, n_X_c = n_X_c, n_X_d = n_X_d,
                 n_X_y = n_X_y, n_X_0 = n_X_0, R2_y = R2_y, R2_d = R2_d, rho = rho, 
                 a = a,dgp_fn = dgp_fn, calibrate_R2 = calibrate_R2,
                 c_d = c_d, c_y = c_y, nsim = nsim, n_splits = n_splits,
                 K = K, alpha_true = alpha_true, rng_seed = rng_seed, ...)}

#=================================
# scenario grids
# baseline: n_X_c=4, n_X_d=0, n_X_y=0, n_X_0=0, R2=0.5, rho=0.5, a = 1

baseline_params <- list(n_X_c = 4, n_X_d = 0, n_X_y = 0, n_X_0 = 0,
                        R2_y = 0.5, R2_d = 0.5, rho = 0.5, a = 1)
alpha_power <- c(0, 0.25, 0.5, 0.75)

make_grid <- function(scenario_name, ...) {
  overrides <- expand.grid(..., stringsAsFactors = FALSE)
  params <- baseline_params
  for (col in names(overrides)) params[[col]] <- NULL
  static <- as.data.frame(params)[rep(1, nrow(overrides)), , drop = FALSE]
  rownames(static) <- NULL
  cbind(scenario = scenario_name, static, overrides)
}

# helper: clone a grid with alpha_true = 0
size_grid <- function(grid, new_name) {
  g <- grid; g$scenario <- new_name; g$alpha_true <- 0; g
}


# Scenario A / Homoskedasticity

grid_a0 <- make_grid("A0", nobs = c(50, 100, 200, 400, 800, 1600))
grid_a0$dgp <- "hom"

grid_a0_p <- make_grid("A0_P", nobs = c(100), alpha_true = c(0, 0.25, 0.5))
grid_a0_p$dgp <- "hom"

grid_a1 <- make_grid("A1", nobs = c(50, 100, 200, 400), n_X_0 = c(0, 6, 16, 36, 76, 156))
grid_a1$dgp <- "hom"

grid_a2 <- make_grid("A2", nobs = c(50, 100, 200, 400), n_X_c = c(4, 10, 20, 40, 80, 160), n_X_0 = 0)
grid_a2$dgp <- "hom"

grid_a2b <- make_grid("A2b",  nobs = 100, n_X_c = 40, n_X_0 = 0, a = c(0.25, 0.5, 1, 1.5, 3))
grid_a2b$dgp <- "hom"

grid_a3 <- cbind(
  scenario = "A3", nobs = 100,
  data.frame(n_X_c = c(8,4,4,2), n_X_d = c(0,4,0,3), n_X_y = c(0,0,4,3), n_X_0 = c(2,2,2,2)),
  R2_y = 0.5, R2_d = 0.5, rho = 0.5, a = 1,
  calibrate_R2 = FALSE, c_d = 0.49, c_y = 0.57, dgp = "hom",
  stringsAsFactors = FALSE)

grid_a4a <- make_grid("A4a", nobs = 100, rho = c(0.1,0.3,0.5,0.7,0.9), n_X_0 = 36)
grid_a4a$dgp <- "hom"

grid_a4b <- make_grid("A4b", nobs = 100, n_X_0 = 36, R2_d = c(0.1,0.3,0.5,0.7,0.9))
grid_a4b$dgp <- "hom"

grid_a4c <- make_grid("A4c", nobs = 100, n_X_0 = 36, R2_y = c(0.1,0.3,0.5,0.7,0.9))
grid_a4c$dgp <- "hom"

grid_a5 <- make_grid("A5", nobs = 100, n_X_u = c(0,1,2,3), u_scale = 0.5)
grid_a5$dgp <- "hom"


# Scenario B -- Heteroskedasticity
grid_b0 <- make_grid("B0", nobs = c(50, 100, 200, 400, 800, 1600))
grid_b0$dgp <- "het"

grid_b1 <- make_grid("B1",
  nobs = c(50, 100, 200, 400), n_X_c = c(4, 10, 20, 40, 60, 80, 160), n_X_0 = 0)
grid_b1$dgp <- "het"


# Scenario C -- Nonlinearity
grid_c1 <- make_grid("C1", nobs = 100, n_X_c = 20, epsilon_m = c(0, 2))
grid_c1$dgp <- "nonlin"; grid_c1$epsilon_y <- 0; grid_c1$n_X_0 <- 0

grid_c2 <- make_grid("C2", nobs = 100, n_X_c = 20, epsilon_y = c(0, 2))
grid_c2$dgp <- "nonlin"; grid_c2$epsilon_m <- 0; grid_c2$n_X_0 <- 0

grid_c3 <- make_grid("C3",
  nobs = c(100, 200), n_X_c = c(4, 20), epsilon_m = c(0, 0.5, 1, 1.5, 2))
grid_c3$dgp <- "nonlin"; grid_c3$epsilon_y <- 1; grid_c3$n_X_0 <- 0


# Scenario D - Ridge investigation
grid_d1 <- make_grid("D1",
  nobs = 100, n_X_c = 40, rho = c(0.5,0.6,0.7,0.8), R2_d = c(0.6,0.7,0.8,0.9), a = 0.5)
grid_d1$dgp <- "het"

grid_d2 <- make_grid("D2",
  nobs = c(100, 200), n_X_c = c(4, 10, 20, 40, 60, 80, 100, 120, 160),
  n_X_0 = 0, rho = 0.6, R2_d = 0.8, a = 0.5)
grid_d2$dgp <- "het"

# robustness checks
grid_r1 <- bind_rows(lapply(c(100, 500, 1000, 2500, 5000, 10000), function(ns) {
  g <- make_grid("R1", nobs = 100); g$dgp <- "hom"; g$nsim <- ns; g}))

grid_r3 <- bind_rows(lapply(c(2, 5, 10), function(k) {
  g <- make_grid("R3", nobs = 100); g$dgp <- "hom"; g$K <- k; g}))


# ---------- S: Size validation (alpha_true = 0) ----------

grid_a1_s <- grid_a1 %>% filter(nobs %in% c(50, 100))
grid_a1_s$scenario <- "A1_S"; grid_a1_s$alpha_true <- 0

grid_b1_s <- size_grid(grid_b1,  "B1_S")
grid_c1_s <- size_grid(grid_c1,  "C1_S")
grid_c2_s <- size_grid(grid_c2,  "C2_S")
grid_c3_s <- size_grid(grid_c3,  "C3_S")
grid_d2_s <- size_grid(grid_d2,  "D2_S")


# ---------- P: Power curves ----------

grid_b1_p <- make_grid("B1_P",
  nobs = 100, n_X_c = c(20, 40, 60), n_X_0 = 0, alpha_true = alpha_power)
grid_b1_p$dgp <- "het"

grid_c1_p <- make_grid("C1_P", nobs = 100, n_X_c = 20, alpha_true = alpha_power)
grid_c1_p$dgp <- "nonlin"; grid_c1_p$epsilon_m <- 2; grid_c1_p$epsilon_y <- 0; grid_c1_p$n_X_0 <- 0

grid_c2_p <- make_grid("C2_P", nobs = 100, n_X_c = 20, alpha_true = alpha_power)
grid_c2_p$dgp <- "nonlin"; grid_c2_p$epsilon_m <- 0; grid_c2_p$epsilon_y <- 2; grid_c2_p$n_X_0 <- 0

grid_c3_p <- make_grid("C3_P", nobs = 100, n_X_c = c(4, 20), alpha_true = alpha_power)
grid_c3_p$dgp <- "nonlin"; grid_c3_p$epsilon_m <- 1; grid_c3_p$epsilon_y <- 1; grid_c3_p$n_X_0 <- 0

grid_d2_p <- make_grid("D2_P",
  nobs = 100, n_X_c = 60, n_X_0 = 0, rho = 0.6, R2_d = 0.8, a = 0.5, alpha_true = alpha_power)
grid_d2_p$dgp <- "het"


# combine everything
full_grid <- bind_rows(
  grid_a0, grid_a1, grid_a2, grid_a2b, grid_a3, grid_a4a, grid_a4b, grid_a4c, grid_a5,
  grid_b0, grid_b1,
  grid_c1, grid_c2, grid_c3,
  grid_d1, grid_d2,
  grid_r1, grid_r3,
  grid_a1_s, grid_b1_s,grid_c1_s, grid_c2_s, grid_c3_s, grid_d2_s, grid_a0_p, grid_b1_p, 
  grid_c1_p, grid_c2_p, grid_c3_p, grid_d2_p)

# finally: execute
active_grid <- full_grid
all_summaries <- vector("list", nrow(active_grid))
skipped_cells <- integer(0)

for (i in seq_len(nrow(active_grid))) {
  cell <- active_grid[i, ]
  safe <- function(col, default) { # 
    if (col %in% names(cell) && !is.na(cell[[col]])) cell[[col]] else default}
  cell_dgp <- safe("dgp", "hom")
  cell_alpha <- safe("alpha_true", alpha_true)
  cell_nsim <- safe("nsim", nsim)
  cell_K <- safe("K", k_folds)
  cell_n_splits <- safe("n_splits", n_splits)
  cell_cal_R2 <- safe("calibrate_R2", TRUE)
  cell_c_d <- safe("c_d", NULL)
  cell_c_y <- safe("c_y", NULL)
  cell_eps_m <- safe("epsilon_m", NULL)
  cell_eps_y <- safe("epsilon_y", NULL)
  cell_n_X_u <- safe("n_X_u", NULL)
  cell_u_scale <- safe("u_scale", NULL)

  cat(paste0("\nCell ", i, "/", nrow(active_grid), " - ", cell$scenario,
             " DGP: ",cell_dgp," - n=",cell$nobs," p_c=", cell$n_X_c,
             " p_0=", cell$n_X_0, "\n"))

  call_args <- list(
    nobs = cell$nobs, n_X_c = cell$n_X_c, n_X_d = cell$n_X_d,
    n_X_y = cell$n_X_y, n_X_0 = cell$n_X_0, R2_y = cell$R2_y, R2_d = cell$R2_d, 
    rho = cell$rho, a = cell$a,
    dgp = cell_dgp, calibrate_R2 = cell_cal_R2,
    c_d = cell_c_d, c_y = cell_c_y, alpha_true = cell_alpha,
    nsim = cell_nsim, n_splits = cell_n_splits, K = cell_K,
    rng_seed = 123 + i, run_rf = (cell_dgp == "nonlin"))
  if (!is.null(cell_eps_m))   call_args$epsilon_m <- cell_eps_m
  if (!is.null(cell_eps_y))   call_args$epsilon_y <- cell_eps_y
  if (!is.null(cell_n_X_u))   call_args$n_X_u <- cell_n_X_u
  if (!is.null(cell_u_scale)) call_args$u_scale <- cell_u_scale

  result <- do.call(run_scenario, call_args)

  # if (is.null(result)) {
  #   skipped_cells <- c(skipped_cells, i)
  #   cat(" skipped \n"); next
  # }

  # save each cell results
  saveRDS(result$raw, file.path(results_path,
    paste0("raw_", cell$scenario, "_", cell_dgp, "_cell", formatC(i, width=3, flag="0"), ".rds")))

  # save everything that might be useful later
  cell_summary <- result$summary %>%
    mutate(scenario = cell$scenario, dgp = cell_dgp, cell_id = i,
           nobs = cell$nobs,
           n_X_c = cell$n_X_c, n_X_d = cell$n_X_d, n_X_y = cell$n_X_y, n_X_0 = cell$n_X_0,
           R2_y = cell$R2_y, R2_d = cell$R2_d, rho = cell$rho, a = cell$a,
           epsilon_m = if (!is.null(cell_eps_m)) cell_eps_m else NA_real_,
           epsilon_y = if (!is.null(cell_eps_y)) cell_eps_y else NA_real_,
           n_X_u   = if (!is.null(cell_n_X_u)) cell_n_X_u else 0L,
           u_scale = if (!is.null(cell_u_scale)) cell_u_scale else 1,
           nsim = cell_nsim, n_splits = cell_n_splits, K = cell_K, .before = 1)

  if (!is.null(result$r2)) {
    cell_summary <- cbind(cell_summary, result$r2[rep(1, nrow(cell_summary)), , drop = FALSE])
    rownames(cell_summary) <- NULL
  }
  all_summaries[[i]] <- cell_summary
}

stopImplicitCluster()

summary_all <- bind_rows(Filter(Negate(is.null), all_summaries))
saveRDS(summary_all, file.path(results_path, "summary_all.rds"))
