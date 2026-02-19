###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nno_2.R
# Selection-on-observables estimation of the ATE of college attendance
# on political participation (yppnscal), using IPW with all 1965 covariates.
###############################################################################

# --- Load data ---------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# --- Identify variables ------------------------------------------------------
outcome   <- "yppnscal"
treatment <- "college"

# All pre-treatment covariates (everything starting with y1965_ or p1965_,
# excluding placebo variables)
covariates <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
covariates <- setdiff(covariates, c("p1965_GPHighSchoolPlacebo",
                                     "p1965_HHCollegePlacebo"))

# --- Handle missing data -----------------------------------------------------
# Convert any character NAs
df[df == "NA"] <- NA

# Work with complete cases on treatment, outcome, and covariates
analysis_vars <- c(treatment, outcome, covariates)
df_complete <- df[complete.cases(df[, analysis_vars]), ]

cat("Sample size after dropping incomplete cases:", nrow(df_complete), "\n")
cat("Treated:", sum(df_complete$college == 1),
    " Control:", sum(df_complete$college == 0), "\n")

# --- Convert categorical variables to factors --------------------------------
# Identify variables with few unique values that may be categorical
for (v in covariates) {
  n_unique <- length(unique(df_complete[[v]]))
  if (n_unique <= 7 && n_unique >= 3) {
    df_complete[[v]] <- as.factor(df_complete[[v]])
  }
}

# --- Estimate propensity scores via logistic regression ----------------------
ps_formula <- as.formula(paste(treatment, "~",
                                paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df_complete, family = binomial(link = "logit"))

df_complete$pscore <- predict(ps_model, type = "response")

# Trim propensity scores to avoid extreme weights
trim_lo <- 0.01
trim_hi <- 0.99
df_trimmed <- df_complete[df_complete$pscore >= trim_lo &
                           df_complete$pscore <= trim_hi, ]
cat("Sample after trimming propensity scores:", nrow(df_trimmed), "\n")

# --- IPW estimation of ATE ---------------------------------------------------
# Horvitz-Thompson style weights
df_trimmed$ipw <- ifelse(df_trimmed$college == 1,
                          1 / df_trimmed$pscore,
                          1 / (1 - df_trimmed$pscore))

# Weighted mean difference = ATE
ate_treated <- weighted.mean(df_trimmed$yppnscal[df_trimmed$college == 1],
                              df_trimmed$ipw[df_trimmed$college == 1])
ate_control <- weighted.mean(df_trimmed$yppnscal[df_trimmed$college == 0],
                              df_trimmed$ipw[df_trimmed$college == 0])
ate_ipw <- ate_treated - ate_control

cat("IPW ATE estimate:", ate_ipw, "\n")

# --- Inference via bootstrap -------------------------------------------------
set.seed(42)
n_boot <- 1000
boot_ates <- numeric(n_boot)

for (b in seq_len(n_boot)) {
  idx <- sample(nrow(df_complete), replace = TRUE)
  boot_df <- df_complete[idx, ]

  # Re-estimate propensity score on bootstrap sample
  boot_ps <- tryCatch(
    suppressWarnings(glm(ps_formula, data = boot_df, family = binomial(link = "logit"))),
    error = function(e) NULL
  )
  if (is.null(boot_ps)) { boot_ates[b] <- NA; next }

  boot_df$pscore <- predict(boot_ps, type = "response")

  # Trim
  boot_df <- boot_df[boot_df$pscore >= trim_lo & boot_df$pscore <= trim_hi, ]

  if (sum(boot_df$college == 1) < 5 || sum(boot_df$college == 0) < 5) {
    boot_ates[b] <- NA; next
  }

  boot_df$ipw <- ifelse(boot_df$college == 1,
                          1 / boot_df$pscore,
                          1 / (1 - boot_df$pscore))

  wm1 <- weighted.mean(boot_df$yppnscal[boot_df$college == 1],
                         boot_df$ipw[boot_df$college == 1])
  wm0 <- weighted.mean(boot_df$yppnscal[boot_df$college == 0],
                         boot_df$ipw[boot_df$college == 0])
  boot_ates[b] <- wm1 - wm0
}

# Remove failed bootstrap iterations
boot_ates <- boot_ates[!is.na(boot_ates)]
cat("Successful bootstrap iterations:", length(boot_ates), "out of", n_boot, "\n")

ci_lower <- quantile(boot_ates, 0.025)
ci_upper <- quantile(boot_ates, 0.975)

cat("95% Bootstrap CI: [", ci_lower, ",", ci_upper, "]\n")

# --- Write results -----------------------------------------------------------
result <- data.frame(
  run       = 2,
  coeff     = ate_ipw,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

out_csv <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

# Append if exists, otherwise create with header
if (file.exists(out_csv)) {
  write.table(result, out_csv, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(result, out_csv, row.names = FALSE)
}

cat("Results written to", out_csv, "\n")
cat("ATE =", ate_ipw, "\n")
cat("95% CI = [", ci_lower, ",", ci_upper, "]\n")
