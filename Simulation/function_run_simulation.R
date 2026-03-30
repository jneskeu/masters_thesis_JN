run_simulation <- function(nobs, n_X_c, n_X_d, n_X_y, n_X_0,R2_y, R2_d, rho, a,
                           dgp_fn = generate_data_hom, calibrate_R2 = TRUE,c_d = NULL, 
                           c_y = NULL, nsim = NSIM, n_splits = N_SPLITS,
                           K = K_FOLDS, alpha_true = ALPHA_TRUE,
                           rng_seed = 123, run_rf = FALSE, ...) {

  registerDoRNG(rng_seed) # for parallel processing

  res <- foreach(
    sim = 1:nsim,
    .packages = c("MASS", "dplyr", "glmnet", "randomForest", "sandwich", "lmtest", "hdm"),
    .errorhandling = "pass"
  ) %dopar% {

    # storage (similar to Fuhr et al but with more metrics, esp. CIs)
    df_res <- data.frame(
      beta_ols = numeric(n_splits), beta_dml_lasso = numeric(n_splits),
      beta_dml_ridge = numeric(n_splits), beta_dml_rf = numeric(n_splits),
      beta_dml_lm = numeric(n_splits), beta_pds = numeric(n_splits),
      se_ols = numeric(n_splits), se_ols_classical = numeric(n_splits),
      se_dml_lasso = numeric(n_splits),
      se_dml_ridge = numeric(n_splits), se_dml_rf = numeric(n_splits),
      se_dml_lm = numeric(n_splits), se_pds = numeric(n_splits),
      ci_lower_ols = numeric(n_splits), ci_upper_ols = numeric(n_splits),
      ci_lower_ols_classical = numeric(n_splits), ci_upper_ols_classical = numeric(n_splits),
      ci_lower_dml_lasso = numeric(n_splits), ci_upper_dml_lasso = numeric(n_splits),
      ci_lower_dml_ridge = numeric(n_splits), ci_upper_dml_ridge = numeric(n_splits),
      ci_lower_dml_rf = numeric(n_splits), ci_upper_dml_rf = numeric(n_splits),
      ci_lower_dml_lm = numeric(n_splits), ci_upper_dml_lm = numeric(n_splits),
      ci_lower_pds = numeric(n_splits), ci_upper_pds = numeric(n_splits),
      r2_d_reduced = numeric(n_splits), r2_y_reduced = numeric(n_splits),
      r2_m_lasso = numeric(n_splits), r2_g_lasso = numeric(n_splits),
      r2_m_ridge = numeric(n_splits), r2_g_ridge = numeric(n_splits),
      r2_m_rf = numeric(n_splits), r2_g_rf = numeric(n_splits),
      r2_m_lm = numeric(n_splits), r2_g_lm = numeric(n_splits)
    )

    # data generation
    sim_data <- dgp_fn(n_obs = nobs, n_X_c = n_X_c, n_X_d = n_X_d,
             n_X_y = n_X_y, n_X_0 = n_X_0,
             alpha = alpha_true, R2_y = R2_y, R2_d = R2_d,
             rho = rho, a = a,
             calibrate_R2 = calibrate_R2, c_d = c_d, c_y = c_y, ...)
    #if (is.null(sim_data)) return(apply(df_res * NA, 2, median))

    df <- sim_data$data
    covs <- setdiff(names(df), c("y","d"))
    fullform <- as.formula(paste0("y ~ d + ", paste(covs, collapse = " + ")))

    p <- length(covs)
    n <- nrow(df)
    skip_ols <- (p >= n - 2) # bail OLS when it cannot be computed

    # save reduced-form R2 where possible
    r2_d_rf <- NA_real_
    r2_y_rf <- NA_real_
    if (!skip_ols){
      X_mat <- as.matrix(df[, covs, drop = FALSE])
      r2_d_rf <- summary(lm(df$d ~ X_mat))$r.squared
      r2_y_rf <- summary(lm(df$y ~ X_mat))$r.squared
    }

    for (split in 1:n_splits) {
      df_res$r2_d_reduced[split] <- r2_d_rf
      df_res$r2_y_reduced[split] <- r2_y_rf
      fold_id <- sample(rep(1:K, length.out = n))
      # OLS
      if (skip_ols) {
        df_res$beta_ols[split] <- NA_real_
        df_res$se_ols[split] <- NA_real_
        df_res$se_ols_classical[split] <- NA_real_
        df_res$ci_lower_ols[split] <- NA_real_
        df_res$ci_upper_ols[split] <- NA_real_
        df_res$ci_lower_ols_classical[split] <- NA_real_
        df_res$ci_upper_ols_classical[split] <- NA_real_
      } else {
        fit_ols <- lm(fullform, df, singular.ok = FALSE)
        b <- coef(fit_ols)["d"]
        se_hc <- sqrt(diag(vcovHC(fit_ols, type = "HC3")))["d"]
        se_cl <- summary(fit_ols)$coefficients["d", "Std. Error"]
        t_crit <- qt(0.975, df = fit_ols$df.residual)

        df_res$beta_ols[split] <- b
        df_res$se_ols[split] <- se_hc
        df_res$se_ols_classical[split] <- se_cl
        df_res$ci_lower_ols[split] <- b - t_crit * se_hc
        df_res$ci_upper_ols[split] <- b + t_crit * se_hc
        df_res$ci_lower_ols_classical[split] <- b - t_crit * se_cl
        df_res$ci_upper_ols_classical[split] <- b + t_crit * se_cl
       } 

      # DML-Lasso
      #tryCatch({
        r <- double_ml_lasso(df, fullform, outcome = "y",
                             treatment = "d", fold_id = fold_id)
        df_res$beta_dml_lasso[split] <- r["beta"]
        df_res$se_dml_lasso[split] <- r["se"]
        df_res$ci_lower_dml_lasso[split] <- r["beta"] - 1.96 * r["se"]
        df_res$ci_upper_dml_lasso[split] <- r["beta"] + 1.96 * r["se"]
        df_res$r2_m_lasso[split] <- r["r2_m"]
        df_res$r2_g_lasso[split] <- r["r2_g"]

      # DML-Ridge
        r <- double_ml_ridge(df, fullform, outcome = "y",
                             treatment = "d", fold_id = fold_id)
        df_res$beta_dml_ridge[split] <- r["beta"]
        df_res$se_dml_ridge[split] <- r["se"]
        df_res$ci_lower_dml_ridge[split] <- r["beta"] - 1.96 * r["se"]
        df_res$ci_upper_dml_ridge[split] <- r["beta"] + 1.96 * r["se"]
        df_res$r2_m_ridge[split] <- r["r2_m"]
        df_res$r2_g_ridge[split] <- r["r2_g"]

      # DML-RF (only for nonlinear scenarios)
      if (run_rf){
        r <- double_ml_rf(df, fullform, outcome = "y",
                          treatment = "d", fold_id = fold_id, ntree = 200)
        df_res$beta_dml_rf[split] <- r["beta"]
        df_res$se_dml_rf[split] <- r["se"]
        df_res$ci_lower_dml_rf[split] <- r["beta"] - 1.96 * r["se"]
        df_res$ci_upper_dml_rf[split] <- r["beta"] + 1.96 * r["se"]
        df_res$r2_m_rf[split] <- r["r2_m"]
        df_res$r2_g_rf[split] <- r["r2_g"]
       }#, error = function(e) {
      #   df_res$beta_dml_rf[split] <<- NA_real_
      #   df_res$se_dml_rf[split] <<- NA_real_
      #   df_res$ci_lower_dml_rf[split] <<- NA_real_
      #   df_res$ci_upper_dml_rf[split] <<- NA_real_
      #   df_res$r2_m_rf[split] <<- NA_real_
      #   df_res$r2_g_rf[split] <<- NA_real_
      # })

      # DML-lm (as benchmark)
      if (skip_ols) {
        df_res$beta_dml_lm[split] <- NA_real_
        df_res$se_dml_lm[split] <- NA_real_
        df_res$ci_lower_dml_lm[split] <- NA_real_
        df_res$ci_upper_dml_lm[split] <- NA_real_
        df_res$r2_m_lm[split] <- NA_real_
        df_res$r2_g_lm[split] <- NA_real_
      } else {
        r <- double_ml_lm(df, fullform, outcome = "y",
                          treatment = "d", fold_id = fold_id)
        df_res$beta_dml_lm[split] <- r["beta"]
        df_res$se_dml_lm[split] <- r["se"]
        df_res$ci_lower_dml_lm[split] <- r["beta"] - 1.96 * r["se"]
        df_res$ci_upper_dml_lm[split] <- r["beta"] + 1.96 * r["se"]
        df_res$r2_m_lm[split] <- r["r2_m"]
        df_res$r2_g_lm[split] <- r["r2_g"]
      }

      # PDS
        r <- post_double_selection(df, outcome = "y", treatment = "d")
        pds_t <- qt(0.975, df = r[["df_residual"]])
        df_res$beta_pds[split] <- r[["beta"]]
        df_res$se_pds[split] <- r[["se"]]
        df_res$ci_lower_pds[split] <- r[["beta"]] - pds_t * r[["se"]]
        df_res$ci_upper_pds[split] <- r[["beta"]] + pds_t * r[["se"]]
    } #### end of split function

    apply(df_res, 2, median) # in case of S > 1
  }

  # filter out failed simulations
   ok <- sapply(res, is.numeric)
  # if (!any(ok)) {
  #   raw <- as.data.frame(matrix(NA_real_, nrow = 0, ncol = length(res[[1]])))
  # } else {
    raw <- as.data.frame(do.call(rbind, res[ok]))
  #}

  # per-method summary
  summarise_method <- function(beta_col, se_col, lower_col, upper_col, label) {
    b <- raw[[beta_col]]
    s <- raw[[se_col]]
    ci_low <- raw[[lower_col]]
    ci_high <- raw[[upper_col]]
    if (all(is.na(b))) {
      return(data.frame(
        estimator = label, alpha_true = alpha_true,
        bias = NA, rmse = NA, emp_SD = NA,
        mean_SE = NA, coverage = NA, reject = NA, power = NA,
        calib_ratio = NA, na_rate = 1, stringsAsFactors = FALSE))
    }
    data.frame(
      estimator = label, alpha_true = alpha_true,
      bias = mean(b - alpha_true, na.rm = TRUE),
      rmse = sqrt(mean((b - alpha_true)^2, na.rm = TRUE)),
      emp_SD = sd(b, na.rm = TRUE),
      mean_SE = mean(s, na.rm = TRUE),
      coverage = mean(ci_low <= alpha_true & ci_high >= alpha_true, na.rm = TRUE),
      reject = mean(ci_low > alpha_true | ci_high < alpha_true, na.rm = TRUE),
      power = mean(ci_low > 0 | ci_high < 0, na.rm = TRUE),
      calib_ratio = sd(b, na.rm = TRUE) / mean(s, na.rm = TRUE),
      na_rate = mean(is.na(b)), stringsAsFactors = FALSE)
  }

  summary_methods <- bind_rows(
    summarise_method("beta_ols", "se_ols", "ci_lower_ols", "ci_upper_ols", "OLS-HC3"),
    summarise_method("beta_ols", "se_ols_classical", "ci_lower_ols_classical","ci_upper_ols_classical", "OLS-Classical"),
    summarise_method("beta_dml_lasso", "se_dml_lasso", "ci_lower_dml_lasso", "ci_upper_dml_lasso", "DML-Lasso"),
    summarise_method("beta_dml_ridge", "se_dml_ridge", "ci_lower_dml_ridge", "ci_upper_dml_ridge", "DML-Ridge"),
    summarise_method("beta_dml_rf", "se_dml_rf", "ci_lower_dml_rf", "ci_upper_dml_rf", "DML-RF"),
    summarise_method("beta_dml_lm", "se_dml_lm", "ci_lower_dml_lm", "ci_upper_dml_lm", "DML-lm"),
    summarise_method("beta_pds", "se_pds", "ci_lower_pds", "ci_upper_pds", "PDS")
  )

  # R2 summary
  r2_cols <- grep("^r2_", names(raw), value = TRUE)
  r2_summary <- as.data.frame(t(colMeans(raw[, r2_cols, drop = FALSE], na.rm = TRUE)))

  list(raw = raw, summary = summary_methods, r2 = r2_summary)
}
