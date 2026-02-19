###############################################################################
# Selection-on-Observables: Effect of College on Political Participation
# Inverse Probability Weighting (IPW) with Propensity Score
###############################################################################

# Read data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# --- Identify covariates ---
# All pre-treatment covariates from 1965 (youth and parent)
# Exclude identifiers, treatment, outcome, and placebo variables
exclude_vars <- c("interviewid", "college", "yppnscal",
                   "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariate_names <- setdiff(names(df), exclude_vars)

cat("Number of covariates:", length(covariate_names), "\n")

# --- Handle missing data ---
# Convert all covariates to numeric (in case of character NAs)
for (v in covariate_names) {
  df[[v]] <- as.numeric(df[[v]])
}

# Drop rows with missing outcome or treatment
df <- df[!is.na(df$yppnscal) & !is.na(df$college), ]
cat("After dropping missing outcome/treatment:", nrow(df), "\n")

# For covariates, impute missing values with the median and add missingness indicators
for (v in covariate_names) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariate_names <- c(covariate_names, miss_flag)
  }
}

cat("After imputation, total covariates (incl. miss flags):", length(covariate_names), "\n")
cat("Treatment (college): ", sum(df$college == 1), " treated, ",
    sum(df$college == 0), " control\n")

# --- Propensity Score Estimation ---
ps_formula <- as.formula(paste("college ~", paste(covariate_names, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

cat("Propensity score range:", round(min(df$pscore), 4), "-",
    round(max(df$pscore), 4), "\n")

# --- Trim extreme propensity scores ---
trim_lo <- 0.01
trim_hi <- 0.99
df_trimmed <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("After trimming propensity scores:", nrow(df_trimmed), "obs remaining\n")

# --- IPW ATE Estimation ---
# Horvitz-Thompson estimator with normalized weights
w1 <- df_trimmed$college / df_trimmed$pscore
w0 <- (1 - df_trimmed$college) / (1 - df_trimmed$pscore)

# Normalize weights within each group
w1_norm <- w1 / sum(w1)
w0_norm <- w0 / sum(w0)

ate_ipw <- sum(w1_norm * df_trimmed$yppnscal) - sum(w0_norm * df_trimmed$yppnscal)
cat("IPW ATE estimate:", round(ate_ipw, 4), "\n")

# --- Bootstrap inference for confidence interval ---
set.seed(42)
n_boot <- 2000
boot_ates <- numeric(n_boot)

for (b in seq_len(n_boot)) {
  idx <- sample(seq_len(nrow(df)), nrow(df), replace = TRUE)
  bdf <- df[idx, ]

  # Re-estimate propensity score on bootstrap sample
  bps <- tryCatch({
    bmod <- glm(ps_formula, data = bdf, family = binomial(link = "logit"))
    predict(bmod, type = "response")
  }, warning = function(w) {
    bmod <- suppressWarnings(glm(ps_formula, data = bdf, family = binomial(link = "logit")))
    predict(bmod, type = "response")
  })

  bdf$pscore <- bps

  # Trim
  bdf <- bdf[bdf$pscore >= trim_lo & bdf$pscore <= trim_hi, ]

  if (nrow(bdf) < 20) {
    boot_ates[b] <- NA
    next
  }

  bw1 <- bdf$college / bdf$pscore
  bw0 <- (1 - bdf$college) / (1 - bdf$pscore)
  bw1_norm <- bw1 / sum(bw1)
  bw0_norm <- bw0 / sum(bw0)

  boot_ates[b] <- sum(bw1_norm * bdf$yppnscal) - sum(bw0_norm * bdf$yppnscal)
}

boot_ates <- boot_ates[!is.na(boot_ates)]
ci_lo <- quantile(boot_ates, 0.025)
ci_hi <- quantile(boot_ates, 0.975)

cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# --- Output ---
result <- data.frame(
  run = 7,
  coefficient = ate_ipw,
  ci_lower = ci_lo,
  ci_upper = ci_hi,
  row.names = NULL
)

write.csv(result, "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv", row.names = FALSE)

cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv\n")
cat("ATE:", round(ate_ipw, 4), " 95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")
