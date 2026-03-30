library(tidyverse)
library(sandwich)
library(lmtest)
library(corrplot)

output_path <- "1_try/_application"
load("1_try/_application/easySHARE_rel9_0_0.rda")
raw <- easySHARE_rel9_0_0
rm(easySHARE_rel9_0_0)

print(paste0("Sample size (raw): n = ", nrow(raw)))
print(paste0("Variables (raw): p = ", ncol(raw)))

# filter to germany wave 9
df <- raw %>%
  filter(country == 12, wavepart == 9)
#rm(raw)


# for replication: load df
saveRDS(df, "df_share.rds")
df <- readRDS("df_share.rds")


# distribution outcome
df %>% 
  count(sphus)

df %>% 
  count(eduyears_mod)


#=====================================================================
# Cleaning
#=====================================================================

# 1. remove variables with many NAs

# count NAs per variable
na_per_var <- df %>% 
  mutate(across(where(is.numeric), ~ifelse(.<0, -99, .))) %>% 
  summarize(across(where(is.numeric), ~sum(. == -99))) %>% 
  pivot_longer(
    everything(),
    names_to = "variable",
    values_to= "na_values") %>% 
  arrange(desc(na_values))
print(na_per_var, n = 999)

# vars with many NAs
vars_many_na <- c(
  "q34_re",
  "books_age10",
  "maths_age10",
  "language_age10",
  "vaccinated",
  "childhood_health",
  "br010_mod",
  "ep011_mod",
  "ep026_mod",
  "income_pct_w1",
  "income_pct_w2",
  "income_pct_w4",
  "income_pct_w5",
  "income_pct_w6",
  "income_pct_w7",
  "income_pct_w8",
  "sp003_3_mod",
  "sp009_3_mod",
  "sp003_2_mod",
  "sp009_2_mod",
  "sp003_1_mod",
  "sp009_1_mod",
  "ep036_mod",
  "ep009_mod",
  "ep013_mod",
  "age_partner",
  "int_partner",
  "gender_partner",
  "ch021_mod",
  "ch007_hh",
  "ch007_km",
  "siblings_alive",
  #"maxgrip",#interesting variable so it stays despite 116 NAs
  "iv009_mod")

vars_collinear <- c(
  "language",# constat - only german
  "wave", # constant - only wave 9
  "int_version", # only 0
  "country", # constant - only germany
  "country_mod",
  "partnerinhh", # only "1" values?
  "hc029_", # constant - only "5" values
  "wavepart", # constant - only 9
  "dn003_mod",#year of birth - perfect correlation with age
  "birth_country",# too few unique values in small samples
  "citizenship",# 
  "dn004_mod",#born in the cntry of interview - too few unique values in small samples
  "int_year", # only one wave here, so almost constant
  "adlwa",#part of "adla" (3 of 5 attributes)
  "iadla"#part of "iadlza" (3 of 5 attributes)
)  
  
vars_metadata <- c(
  "hhid", # string
  "coupleid", # string
  "mergeid",# string
  "int_month", # month of interview
  "dn002_mod" #month of birth
)

# these depression symptoms are already aggregated in "eurod" and would lead to 
#perfect multicollinearity in many subsamples
vars_euro <- c(
  "euro2",
  "euro3",
  "euro10",
  "euro4",
  "euro6",
  "euro7",
  "euro11",
  "euro12",
  "euro9", 
  "euro1",
  "euro5",
  "euro8"
)

vars_remove <- c(vars_many_na, 
                 vars_collinear, 
                 vars_metadata,
                 vars_euro)

df_na_rm <- df %>% 
  select(-all_of(vars_remove)) %>% 
  filter(if_all(everything(), ~.>= 0)) #remove NAs (in SHARE, thats everything sub zero)

print(paste0("Obs after cleaning: n = ", nrow(df_na_rm)))
print(paste0("Variables after cleaning: p = ", ncol(df_na_rm)))

df <- df_na_rm


#======================================================================
# Sorting data
#=====================================================================
# positive selection (from the remaining)

# Potentially relevant variables
x_main <-  c(
  "maxgrip",#grip strength
  "female",
  "age",
  "casp", #quality of life
  "mobilityind",
  "lgmuscle", # large muscle index
  "eurod", # euro -> depression, summarizes the euroX variables so they're not included
  "recall_2",
  "bmi",
  "recall_1",
  "ch001_",# nr of children
  "ep005_",#current job situation
  "sp008_",#Given help to others outside the household
  "sp002_mod",#Received help from outside the household
  "hc012_",#hospital stay
  "orienti",#Orientation to date
  "chronic_mod",
  "br015_",#Vigorous activities
  "adla",#activities of daily living
  "iadlza",#instrumental activities
  "smoking",
  "ever_smoked",
  "mar_stat",
  "hc002_mod",#doctor visits
  #"birth_country", # replaced later with dummy below
  #"foreign_citizenship", # replacement
  #"citizenship",# replaced later with dummy below
  #"foreign_citizenship",# replacement
  "hhsize",
  "thinc_m",
  "father_alive",
  "mother_alive"
)

# big five personality attributes: high p, low signal?
x_bigfive <- c(
  "bfi10_neuro_mod",
  "bfi10_consc_mod",
  "bfi10_open_mod",
  "bfi10_extra_mod",
  "bfi10_agree_mod"
)


# potentially highly correlated with something in main sample
x_corr <- c(
  "co007_",# household able to make ends meet, perhaps correlated w/ income (thinc_m)
  "income_pct_w9", #income percentile, perhaps correlated w/ thinc_m (hh income)
  "bmi2",#correlates with BMI (categorical version)
  "finemotor", # with adla
  "grossmotor"# with lgmuscle
)

#correlates with treatment
x_corr_d <- c(
  "isced1997_r",
  "numeracy_1",
  "numeracy_2"
)

treatment <- "eduyears_mod"
outcome <-   "sphus"

x <- c(x_main,
       x_bigfive,
       x_corr,
       x_corr_d)

w <- c(x, treatment, outcome)


# check if variables were lost on the way
check <- c(vars_remove, w)
length(check) # should be 108
setdiff(colnames(raw), check) #find lost variables
rm(check)



#==============================
# Correlation analysis
#==============================

#check correlation with specific variable:
v <- treatment
df %>%
  summarise(across(all_of(x), ~ cor(.x, .data[[v]], use = "complete.obs"))) %>%
  tidyr::pivot_longer(
    everything(),
    names_to = "variable",
    values_to = "correlation"
  ) %>%
  arrange(desc(abs(correlation)))

# corr matrix
cor_mat <- df %>%
  select(all_of(w)) %>%
  cor(use = "complete.obs")

corrplot(
  cor_mat,
  method = "color",
  type = "lower",
  tl.col = "black",
  tl.cex = 0.4,   # sehr kleine Achsenbeschriftung
  cl.cex = 0.7,   # Farbskalenbeschriftung
  addCoef.col = NULL  # keine Zahlen in der Matrix
)


#=======================================================
# Handle categorical variables
#=======================================================

# create dummies for the two other categorial vars
cat_vars <- c("ep005_", "mar_stat")

df <- df %>% 
  mutate(across(all_of(cat_vars), as.factor))

df$ep005_ <- relevel(df$ep005_, ref = "97")
df$mar_stat <- relevel(df$mar_stat, ref = "1")

df_dummies <- model.matrix(~ ep005_ + mar_stat, df)[,-1] %>% 
  as.data.frame()

#head(df_dummies, 999)
df_dummies <- df_dummies %>% 
  select(ep005_1,
         #ep005_2,
         #ep005_3,
         #mar_stat5,
         mar_stat6)

df <- df %>% # remove original vars from df
  select(-ep005_, -mar_stat)
df <- bind_cols(df, as_tibble(df_dummies))
#adapt variable name list
x_main <- c(x_main[!x_main %in% c("ep005_", "mar_stat")], colnames(df_dummies))


#=======================================
# Variable engineering

df <- df %>%
  mutate(
    female_eurod = female * eurod,
    female_age= female * age,
    female_casp = female * casp,
    age_eurod = age * eurod,
    female_maxgrip = female * maxgrip,
    chronic_mobil = chronic_mod * mobilityind,
    age_chronic = age * chronic_mod,
    bmi_smoking = bmi * smoking,
    female_smoking = female * smoking,
    eurod_casp = eurod * casp,
    age_bmi = age * bmi,
    eurod_iadlza = eurod * iadlza,
    chronic_adla = chronic_mod * adla,
    age_sq = age^2,
    bmi_sq = bmi^2,
    casp_sq = casp^2,
    lgmuscle_sq = lgmuscle^2,
    eurod_sq = eurod^2,
    log_thinc = log(thinc_m + 1),
    log_age = log(age)
  )

x_engineered <- c("age_sq", "bmi_sq", "casp_sq", "log_thinc",
                  "female_eurod", "female_casp", "chronic_mobil",
                  "age_chronic", "bmi_smoking", "eurod_casp", "female_age",
                  "age_eurod","female_maxgrip","female_smoking",
                  "age_bmi","eurod_iadlza","chronic_adla","lgmuscle_sq",
                  "eurod_sq","log_age")




#===============================================
# Create dfs
# 
# df_main     <- df %>% select(all_of(x_main))
# df_engineered <- df %>% select(all_of(x_engineered))
# df_bigfive  <- df %>% select(all_of(x_bigfive))
# df_corr     <- df %>% select(all_of(x_corr))
# df_corr_d   <- df %>% select(all_of(x_corr_d))
# df_dummies  <- df_dummies# %>% select(-ep005_97)

sets <- list(
  list(label = "1", vars = x_main),
  list(label = "2", vars = c(x_main, x_engineered)),
  list(label = "3", vars = c(x_main, x_engineered, x_bigfive, x_corr))
)

spec_labels <- sapply(sets, `[[`, "label")

for (s in sets) cat(s$label, ": p =", length(s$vars), "\n")

standardise <- function(col) {
  s <- sd(col)
  if (s > 0) (col - mean(col)) / s else rep(0, length(col))
}

prepare_data <- function(data, control_vars) {
  y <- data[[outcome]]
  d <- standardise(data[[treatment]])
  X <- apply(as.matrix(data[, control_vars, drop = FALSE]), 2, standardise)
  X <- X[, apply(X, 2, sd) > 0, drop = FALSE]
  original_names <- colnames(X)
  colnames(X) <- paste0("X_", seq_len(ncol(X)))
  result <- as_tibble(cbind(y = y, d = d, X))
  attr(result, "feature_map") <- setNames(original_names, colnames(X))
  result
}

# named list of DML functions
dml_fns <- list(
  lasso = double_ml_lasso,
  ridge = double_ml_ridge,
  rf    = double_ml_rf
)

run_methods <- function(analysis_df, K = 5, seed = 123, S = 3) {
  
  x_names <- grep("^X_", names(analysis_df), value = TRUE)
  fml <- as.formula(paste("y ~ d +", paste(x_names, collapse = " + ")))
  p <- length(x_names)
  n <- nrow(analysis_df)
  # OLS can fail when leverage values = 1 (e.g. with outlier dummies)
  ols_res <- tryCatch({
    fit <- lm(fml, data = analysis_df)
    list(
      beta = coef(fit)["d"],
      se   = sqrt(sandwich::vcovHC(fit, type = "HC3")["d", "d"])
    )
  }, error = function(e) list(beta = NA_real_, se = NA_real_))
  
  pds_res <- tryCatch(
    post_double_selection(analysis_df, outcome = "y", treatment = "d"),
    error = function(e) list(beta = NA_real_, se = NA_real_)
  )
  
  # DML with S splits
  dml_betas <- dml_vars <- matrix(
    NA_real_, S, length(dml_fns),
    dimnames = list(NULL, names(dml_fns))
  )
  
  set.seed(seed)
  for (s in seq_len(S)) {
    fold_id <- sample(rep(1:K, length.out = n))
    for (nm in names(dml_fns)) {
      r <- dml_fns[[nm]](analysis_df, fml, outcome = "y",
                         treatment = "d", fold_id = fold_id)
      dml_betas[s, nm] <- r["beta"]
      dml_vars[s, nm]  <- r["se"]^2
    }
  }
  
  med_beta <- apply(dml_betas, 2, median, na.rm = TRUE)
  med_se   <- sqrt(apply(dml_vars, 2, median, na.rm = TRUE))
  
  # crit values
  crit_t <- qt(0.975, df = n - p - 1)
  crit_z <- qnorm(0.975)
  crits  <- c(crit_t, rep(crit_z, 4))
  
  tibble(
    method = method_levels,
    beta = c(ols_res$beta, med_beta["lasso"], med_beta["ridge"],
             med_beta["rf"], pds_res$beta),
    se = c(ols_res$se, med_se["lasso"], med_se["ridge"],
           med_se["rf"], pds_res$se), p=p,n=n
  ) %>%
    mutate(
      ci_lower = beta-crits*se,
      ci_higher = beta+crits*se
    )
}

############################################
#### Full sample baseline
############################################

print("Full sample baseline")
baseline_df <- map2_dfr(sets, spec_labels, function(sp, lab) {
  adf <- prepare_data(df, sp$vars)
  run_methods(adf, seed = 123, S = 3) %>%
    mutate(spec = lab)
})

baseline_df <- baseline_df %>%
  mutate(
    spec = factor(spec, levels = spec_labels),
    method = factor(method, levels = method_levels)
  )

# print(
#   baseline_df %>%
#     select(spec, method, beta, se, ci_lower, ci_higher, p) %>%
#     mutate(across(where(is.numeric), ~ round(., 4))),
#   n = 30
# )

# R2 values

r2_df <- map_dfr(sets, function(sp) {
  adf <- prepare_data(df, sp$vars)
  x_names <- grep("^X_", names(adf), value = TRUE)
  xfml <- paste(x_names, collapse = " + ")
  r2_y <- summary(lm(paste("y ~", xfml), data = adf))$r.squared
  r2_d <- summary(lm(paste("d ~", xfml), data = adf))$r.squared
  tibble(spec = sp$label, p = length(x_names), r2_y = r2_y, r2_d = r2_d)
})

r2_df <- r2_df %>% mutate(spec = factor(spec, levels = spec_labels))

print("R2 full sample")
print(r2_df)
write_csv(baseline_df, "results_baseline.csv")
write_csv(r2_df, "results_r2_table.csv")


######################################
## Subsampling @ n = 100, 200
######################################

subsample_sizes <- c(100, 200)
n_draws <- 10
set.seed(123)

sub_grid <- expand_grid(
  spec_idx = seq_along(sets),
  n_sub = subsample_sizes,
  draw = seq_len(n_draws)
)

sub_df <- pmap_dfr(sub_grid, function(spec_idx, n_sub, draw) {
  sp  <- sets[[spec_idx]]
  idx <- sample(nrow(df), n_sub)
  adf <- tryCatch(prepare_data(df[idx, ], sp$vars), error = function(e) NULL)
  if (is.null(adf)) return(NULL)
  run_methods(adf, seed = 123 + draw, S = 3) %>%
    mutate(spec = sp$label, n_sub = n_sub, draw = draw)
})

sub_df <- sub_df %>%
  mutate(
    spec = factor(spec, levels = spec_labels),
    method = factor(method, levels = method_levels),
    n_label = paste0("n = ", n_sub)
  )

sub_summary <- sub_df %>%
  mutate(reject = abs(beta / se) > 1.96) %>%
  group_by(spec, n_sub, method) %>%
  summarise(
    median_beta = median(beta, na.rm = TRUE),
    sd_beta = sd(beta, na.rm = TRUE),
    median_se = median(se, na.rm = TRUE),
    rejection_share = mean(reject, na.rm = TRUE),
    .groups = "drop"
  )

print("Summary")
print(sub_summary %>% mutate(across(where(is.numeric), ~ round(., 4))), n = 60
)
write_csv(sub_df, "results_subsampling.csv")
write_csv(sub_summary, "results_subsampling_summary.csv")


#############################
### Sensitivity to S (takes a while)
############################

s_values <- c(1, 3, 5, 11, 21)
n_reps <- 10
adf_s <- prepare_data(df, sets[[2]]$vars)
s_grid <- expand_grid(S_val = s_values, draw = seq_len(n_reps))

s_df <- pmap_dfr(s_grid, function(S_val, draw) {
  run_methods(adf_s, seed = 100 + draw, S = S_val) %>%
    mutate(S_val = S_val, draw = draw, spec = sets[[2]]$label)
})

s_df <- s_df %>%
  mutate(
    S_label = factor(paste0("S=", S_val), levels = paste0("S=", s_values)),
    method = factor(method, levels = method_levels)
  )

write_csv(s_df, "results_s_sensitivity.csv")

