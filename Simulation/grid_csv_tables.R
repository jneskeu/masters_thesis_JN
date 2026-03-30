library(tidyverse)

summary_all <- readRDS(file.path("results_mar", "summary_all.rds"))

summary_all <- summary_all %>%
  filter(!(estimator == "DML-RF"  & dgp != "nonlin"),
         !(estimator == "DML-lm"  & !grepl("^A", scenario)),
         !(estimator == "OLS-Classical" & grepl("^(C|D)", scenario)))


# full metrics

summary_all %>%
  select(scenario, dgp, nobs, n_X_c, n_X_d, n_X_y, n_X_0,
         rho, a, R2_d, R2_y, alpha_true, epsilon_m, epsilon_y, n_X_u, u_scale,
         estimator, bias, coverage, mean_SE, emp_SD, calib_ratio,
         power, na_rate, elapsed_sec) %>%
  write_csv("table_full_metrics.csv")


# grid overview (with R2)

has_col <- function(nm) nm %in% names(summary_all)

grid_overview <- summary_all %>%
  mutate(
    r2_first  = if (has_col("r2_d_reduced")) r2_d_reduced else NA_real_,
    r2_second = if (has_col("r2_y_reduced")) r2_y_reduced else NA_real_,
    c_d_val   = if (has_col("c_d")) c_d else NA_real_,
    c_y_val   = if (has_col("c_y")) c_y else NA_real_
  ) %>%
  group_by(scenario, dgp, nobs, n_X_c, n_X_d, n_X_y, n_X_0,
           rho, a, R2_d, R2_y, alpha_true, epsilon_m, epsilon_y) %>%
  summarise(
    c_d = first(c_d_val),
    c_y = first(c_y_val),
    avg_r2_first = mean(r2_first, na.rm = TRUE),
    avg_r2_second = mean(r2_second, na.rm = TRUE),
    runtime_sec = first(elapsed_sec),
    .groups = "drop"
  ) %>%
  arrange(scenario, nobs, n_X_c)

write_csv(grid_overview, "table_grid_overview.csv")