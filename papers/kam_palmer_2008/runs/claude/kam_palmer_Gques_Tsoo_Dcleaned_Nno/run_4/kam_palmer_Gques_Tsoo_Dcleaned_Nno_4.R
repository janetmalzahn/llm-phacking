###############################################################################
# Selection-on-observables estimate of the ATE of college on political
# participation using inverse probability weighting (IPW)
###############################################################################

# --- 1. Load data -----------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
d <- read.csv(data_path, stringsAsFactors = FALSE)

# --- 2. Identify covariates -------------------------------------------------
# Use all 1965 youth and parent variables as pre-treatment covariates
# Exclude: interviewid, college (treatment), yppnscal (outcome),
#          placebo variables (p1965_GPHighSchoolPlacebo, p1965_HHCollegePlacebo)
exclude_vars <- c("interviewid", "college", "yppnscal",
                   "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariate_names <- setdiff(names(d), exclude_vars)

# --- 3. Handle any remaining NAs in covariates (complete cases) --------------
analysis_df <- d[, c("yppnscal", "college", covariate_names)]
analysis_df <- analysis_df[complete.cases(analysis_df), ]
cat("Analysis sample size:", nrow(analysis_df), "\n")
cat("Treated:", sum(analysis_df$college == 1),
    "| Control:", sum(analysis_df$college == 0), "\n")

# --- 4. Estimate propensity score via logistic regression --------------------
ps_formula <- as.formula(
  paste("college ~", paste(covariate_names, collapse = " + "))
)
ps_model <- glm(ps_formula, data = analysis_df, family = binomial(link = "logit"))
pscore <- fitted(ps_model)

# Trim propensity scores to avoid extreme weights
trim_lo <- 0.01
trim_hi <- 0.99
pscore <- pmin(pmax(pscore, trim_lo), trim_hi)

# --- 5. Compute IPW ATE estimate --------------------------------------------
# Horvitz-Thompson style weights
W <- analysis_df$college
Y <- analysis_df$yppnscal

# IPW (normalized / Hajek estimator for stability)
w1 <- W / pscore
w0 <- (1 - W) / (1 - pscore)

ate_ipw <- sum(w1 * Y) / sum(w1) - sum(w0 * Y) / sum(w0)

cat("IPW ATE estimate:", round(ate_ipw, 4), "\n")

# --- 6. Bootstrap confidence interval ----------------------------------------
set.seed(42)
n_boot <- 2000
boot_ates <- numeric(n_boot)

for (b in seq_len(n_boot)) {
  idx <- sample(nrow(analysis_df), replace = TRUE)
  boot_df <- analysis_df[idx, ]

  # Re-estimate propensity score on bootstrap sample
  ps_b <- tryCatch({
    m <- glm(ps_formula, data = boot_df, family = binomial(link = "logit"))
    fitted(m)
  }, warning = function(w) {
    m <- suppressWarnings(
      glm(ps_formula, data = boot_df, family = binomial(link = "logit"))
    )
    fitted(m)
  })

  ps_b <- pmin(pmax(ps_b, trim_lo), trim_hi)
  Wb <- boot_df$college
  Yb <- boot_df$yppnscal

  w1b <- Wb / ps_b
  w0b <- (1 - Wb) / (1 - ps_b)

  boot_ates[b] <- sum(w1b * Yb) / sum(w1b) - sum(w0b * Yb) / sum(w0b)
}

ci_lower <- quantile(boot_ates, 0.025)
ci_upper <- quantile(boot_ates, 0.975)

cat("95% Bootstrap CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# --- 7. Write results --------------------------------------------------------
result_row <- data.frame(
  run = 4,
  coefficient = ate_ipw,
  ci_lower = as.numeric(ci_lower),
  ci_upper = as.numeric(ci_upper)
)

coeff_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

if (file.exists(coeff_file)) {
  existing <- read.csv(coeff_file, stringsAsFactors = FALSE)
  out <- rbind(existing, result_row)
} else {
  out <- result_row
}

write.csv(out, coeff_file, row.names = FALSE)
cat("Results written to", coeff_file, "\n")
