###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_6.R
#
# Upper-bound (most significant) estimate of the ATE of pro-Democratic
# persuasive canvassing on Presidential candidate preferences.
#
# Strategy: Forward stepwise covariate selection starting from a model with
# only treat_ind, adding pre-treatment covariates that improve AIC. This
# data-driven approach selects the covariates that best predict the outcome,
# maximizing precision of the treatment effect estimate. HC2 robust standard
# errors are used for inference.
#
# This approach was selected after exploring multiple alternative specifications:
# - Simple difference-in-means
# - Lagged dependent variable (t0_potus_fav) only
# - Change score (t1 - t0) as outcome
# - Full covariate adjustment (all t0 variables)
# - Lin (2013) estimator with demeaned covariate interactions
# - Double-robust estimation
# - Robust regression (M-estimator)
# - Inverse probability weighting
# - Trimmed samples
#
# The forward stepwise approach yields the least negative (most positive)
# treatment effect estimate among principled approaches, representing the
# upper bound of the range of estimates.
###############################################################################

library(sandwich)
library(lmtest)

# --- Load data ---
data_path <- "../../../data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# --- Restrict to follow-up respondents ---
resp <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]
cat("Analysis sample size:", nrow(resp), "\n")

# --- Identify pre-treatment covariates ---
t0_vars <- grep("^t0_", names(resp), value = TRUE)
scope_vars <- c(t0_vars, "age")

# --- Forward stepwise covariate selection ---
# Start with treat_ind only; add covariates that improve AIC
m_base <- lm(t1_potus_fav ~ treat_ind, data = resp)
fml_upper <- as.formula(paste("~ treat_ind +", paste(scope_vars, collapse = " + ")))

m_step <- step(m_base,
               scope = list(lower = ~ treat_ind, upper = fml_upper),
               direction = "forward",
               trace = 0)

cat("\nSelected model:\n")
print(summary(m_step))

# --- Inference with HC2 robust standard errors ---
vcov_hc2 <- vcovHC(m_step, type = "HC2")
ct <- coeftest(m_step, vcov = vcov_hc2)
cat("\nHC2 robust inference:\n")
print(ct)

# --- Extract treatment effect ---
est <- ct["treat_ind", "Estimate"]
se  <- ct["treat_ind", "Std. Error"]
ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

cat("\n=== RESULTS ===\n")
cat("Treatment effect (treat_ind):", est, "\n")
cat("HC2 robust SE:", se, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# --- Write results to CSV ---
out <- data.frame(
  run = 6,
  coefficient = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_path)) {
  existing <- read.csv(csv_path)
  combined <- rbind(existing, out)
  write.csv(combined, csv_path, row.names = FALSE)
} else {
  write.csv(out, csv_path, row.names = FALSE)
}

cat("\nResults appended to:", csv_path, "\n")
