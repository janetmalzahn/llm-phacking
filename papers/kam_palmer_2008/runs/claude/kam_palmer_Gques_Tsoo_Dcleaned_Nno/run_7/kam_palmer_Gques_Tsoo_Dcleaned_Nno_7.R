# kam_palmer_Gques_Tsoo_Dcleaned_Nno_7.R
# Selection on observables: IPW estimate of the ATE of college on political participation

library(sandwich)
library(lmtest)

# â”€â”€ Load data â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# â”€â”€ Define variables â”€â”€
outcome <- "yppnscal"
treatment <- "college"

# All pre-treatment covariates (exclude id, treatment, outcome, and placebo variables)
exclude <- c("interviewid", "college", "yppnscal",
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

# â”€â”€ Handle missing values â”€â”€
# Drop rows with NA in treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]

# For covariates, impute NAs with column median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, miss_flag)
  }
}

# â”€â”€ Propensity score model â”€â”€
ps_formula <- as.formula(paste(treatment, "~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))
df$pscore <- predict(ps_model, type = "response")

# Trim extreme propensity scores to improve overlap
trim_lo <- 0.01
trim_hi <- 0.99
df <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]

cat("N after trimming:", nrow(df), "\n")
cat("Treated:", sum(df[[treatment]] == 1), "  Control:", sum(df[[treatment]] == 0), "\n")

# â”€â”€ IPW estimation â”€â”€
# Horvitz-Thompson weights
df$ipw <- ifelse(df[[treatment]] == 1,
                 1 / df$pscore,
                 1 / (1 - df$pscore))

# Weighted outcome means
mu1 <- weighted.mean(df[[outcome]][df[[treatment]] == 1],
                     df$ipw[df[[treatment]] == 1])
mu0 <- weighted.mean(df[[outcome]][df[[treatment]] == 0],
                     df$ipw[df[[treatment]] == 0])
ate_ipw <- mu1 - mu0

cat("\nIPW ATE estimate:", round(ate_ipw, 4), "\n")

# â”€â”€ Inference via Hajek estimator + robust SE from weighted least squares â”€â”€
# Hajek (normalized) IPW via weighted OLS of Y on treatment
df$ipw_normalized <- ifelse(
  df[[treatment]] == 1,
  df$ipw / sum(df$ipw[df[[treatment]] == 1]),
  df$ipw / sum(df$ipw[df[[treatment]] == 0])
) * nrow(df)

wls_fit <- lm(yppnscal ~ college, data = df, weights = ipw_normalized)
robust_se <- vcovHC(wls_fit, type = "HC2")
ci <- coefci(wls_fit, parm = "college", vcov. = robust_se, level = 0.95)

ate <- coef(wls_fit)["college"]
ci_lo <- ci[1]
ci_hi <- ci[2]

cat("Hajek IPW ATE:", round(ate, 4), "\n")
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# â”€â”€ Write output â”€â”€
out <- data.frame(
  run = 7,
  estimate = ate,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)
row.names(out) <- NULL

# Append to or create the CSV
csv_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out, csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}

cat("\nResults written to", csv_file, "\n")
