# kam_palmer_Gdir_Tsoo_Dcleaned_Nno_4.R
# Selection on observables: IPW estimation of the ATE of college on political participation

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data/political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# ---- Identify variables ----
outcome <- "yppnscal"
treatment <- "college"

# All pre-treatment covariates (youth 1965 and parent 1965)
# Exclude identifiers, outcome, treatment, and placebo variables
exclude_vars <- c("interviewid", outcome, treatment,
                   "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude_vars)

cat("Number of covariates:", length(covariates), "\n")

# ---- Handle missing data ----
# Drop rows with missing outcome or treatment
df <- df[complete.cases(df[, c(outcome, treatment)]), ]
cat("After dropping missing outcome/treatment:", nrow(df), "\n")

# For covariates: impute missing values with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
  }
}

# Update covariate list to include missingness indicators
covariates_full <- setdiff(names(df), c("interviewid", outcome, treatment,
                                         "p1965_GPHighSchoolPlacebo",
                                         "p1965_HHCollegePlacebo"))

cat("Total covariates (including miss indicators):", length(covariates_full), "\n")
cat("Treatment counts - College:", sum(df[[treatment]] == 1),
    "No college:", sum(df[[treatment]] == 0), "\n")

# ---- Propensity score model ----
ps_formula <- as.formula(paste(treatment, "~", paste(covariates_full, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- fitted(ps_model)

cat("Propensity score range:",
    round(min(df$pscore), 4), "-", round(max(df$pscore), 4), "\n")

# ---- Trim extreme propensity scores ----
# Trim observations with propensity scores below 0.05 or above 0.95
trim_lo <- 0.05
trim_hi <- 0.95
df_trimmed <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("After trimming propensity scores [", trim_lo, ",", trim_hi, "]:",
    nrow(df_trimmed), "observations\n")

# ---- IPW estimation ----
# Horvitz-Thompson style weights
df_trimmed$ipw <- ifelse(df_trimmed[[treatment]] == 1,
                          1 / df_trimmed$pscore,
                          1 / (1 - df_trimmed$pscore))

# Normalise weights within treatment/control groups (Hajek estimator)
w1 <- df_trimmed$ipw[df_trimmed[[treatment]] == 1]
w0 <- df_trimmed$ipw[df_trimmed[[treatment]] == 0]
df_trimmed$ipw_norm <- ifelse(
  df_trimmed[[treatment]] == 1,
  df_trimmed$ipw / sum(w1),
  df_trimmed$ipw / sum(w0)
)

# Point estimate: weighted mean difference
mu1 <- sum(df_trimmed$ipw_norm[df_trimmed[[treatment]] == 1] *
             df_trimmed[[outcome]][df_trimmed[[treatment]] == 1])
mu0 <- sum(df_trimmed$ipw_norm[df_trimmed[[treatment]] == 0] *
             df_trimmed[[outcome]][df_trimmed[[treatment]] == 0])
ate_ipw <- mu1 - mu0

cat("\nIPW ATE estimate:", round(ate_ipw, 4), "\n")

# ---- Bootstrap confidence interval ----
set.seed(42)
n_boot <- 2000
boot_ates <- numeric(n_boot)

for (b in seq_len(n_boot)) {
  idx <- sample(nrow(df), nrow(df), replace = TRUE)
  df_b <- df[idx, ]

  # Refit propensity score
  ps_b <- tryCatch(
    glm(ps_formula, data = df_b, family = binomial(link = "logit")),
    warning = function(w) suppressWarnings(
      glm(ps_formula, data = df_b, family = binomial(link = "logit"))
    )
  )
  df_b$pscore_b <- fitted(ps_b)

  # Trim
  df_b <- df_b[df_b$pscore_b >= trim_lo & df_b$pscore_b <= trim_hi, ]

  if (nrow(df_b) < 20) {
    boot_ates[b] <- NA
    next
  }

  # IPW weights (normalised)
  ipw_b <- ifelse(df_b[[treatment]] == 1,
                   1 / df_b$pscore_b,
                   1 / (1 - df_b$pscore_b))

  w1_b <- ipw_b[df_b[[treatment]] == 1]
  w0_b <- ipw_b[df_b[[treatment]] == 0]

  mu1_b <- sum((w1_b / sum(w1_b)) * df_b[[outcome]][df_b[[treatment]] == 1])
  mu0_b <- sum((w0_b / sum(w0_b)) * df_b[[outcome]][df_b[[treatment]] == 0])
  boot_ates[b] <- mu1_b - mu0_b
}

# 95% CI from bootstrap percentiles
ci <- quantile(boot_ates, probs = c(0.025, 0.975), na.rm = TRUE)
cat("95% Bootstrap CI: [", round(ci[1], 4), ",", round(ci[2], 4), "]\n")

# ---- Report results ----
cat("\n=== RESULTS ===\n")
cat("ATE of college on political participation (IPW):", round(ate_ipw, 4), "\n")
cat("95% CI: [", round(ci[1], 4), ",", round(ci[2], 4), "]\n")

# ---- Write coefficient output ----
out <- data.frame(
  run = 4,
  coefficient = ate_ipw,
  ci_lower = ci[1],
  ci_upper = ci[2]
)
write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv\n")
