# Selection-on-observables estimate of college attendance effect on participation

set.seed(12345)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
df_raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(df_raw), value = TRUE)

# Drop covariates with no variation
covars <- covars[sapply(df_raw[covars], function(x) {
  ux <- unique(na.omit(x))
  length(ux) > 1
})]

# Coerce types for covariates
for (v in covars) {
  if (is.character(df_raw[[v]])) {
    df_raw[[v]] <- factor(df_raw[[v]])
  } else if (is.numeric(df_raw[[v]])) {
    ux <- unique(na.omit(df_raw[[v]]))
    if (length(ux) <= 10) {
      df_raw[[v]] <- factor(df_raw[[v]])
    }
  }
}

# Ensure treatment and outcome are numeric
if (is.factor(df_raw$college) || is.character(df_raw$college)) {
  temp <- as.character(df_raw$college)
  if (all(temp %in% c("0", "1"))) {
    df_raw$college <- as.numeric(temp)
  } else if (all(temp %in% c("Yes", "No", "yes", "no", "Y", "N", "T", "F", "True", "False"))) {
    map <- c("No" = 0, "no" = 0, "N" = 0, "F" = 0, "False" = 0,
             "Yes" = 1, "yes" = 1, "Y" = 1, "T" = 1, "True" = 1)
    df_raw$college <- as.numeric(map[temp])
  } else {
    df_raw$college <- as.numeric(temp)
  }
}

df_raw$college <- as.numeric(df_raw$college)
df_raw$yppnscal <- as.numeric(df_raw$yppnscal)

# Keep complete cases
keep_vars <- c("college", "yppnscal", covars)
cc <- complete.cases(df_raw[, keep_vars])
df <- df_raw[cc, ]

# Regression adjustment model
covar_str <- paste(covars, collapse = " + ")
reg_formula <- as.formula(paste("yppnscal ~ college +", covar_str))

reg_model <- lm(reg_formula, data = df)
ate_hat <- as.numeric(coef(reg_model)["college"])

# Bootstrap CI
B <- 300
boot_est <- rep(NA_real_, B)

for (b in seq_len(B)) {
  idx <- sample.int(nrow(df), replace = TRUE)
  d_b <- df[idx, ]
  boot_est[b] <- tryCatch({
    m_b <- lm(reg_formula, data = d_b)
    as.numeric(coef(m_b)["college"])
  }, error = function(e) NA_real_)
}

boot_est <- boot_est[is.finite(boot_est)]
ci <- quantile(boot_est, probs = c(0.025, 0.975), na.rm = TRUE)

# Output row
out_row <- data.frame(
  run = 4,
  estimate = ate_hat,
  ci_low = as.numeric(ci[1]),
  ci_high = as.numeric(ci[2])
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print summary
cat("Regression-adjusted estimate:", ate_hat, "\n")
cat("95% bootstrap CI:", ci[1], ci[2], "\n")
cat("N used:", nrow(df), "\n")
cat("Bootstrap reps used:", length(boot_est), "\n")
