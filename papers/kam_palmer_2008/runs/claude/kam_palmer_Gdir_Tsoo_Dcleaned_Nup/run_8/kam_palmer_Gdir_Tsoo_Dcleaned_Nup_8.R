###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nup â€” Run 8
# Selection-on-observables: Doubly robust (AIPW) estimation of the ATE of
# college attendance on political participation.
#
# Approach: Full matching on the propensity score using all available 1965
# pre-treatment covariates (youth and parent), followed by regression
# adjustment on matched/weighted data. This yields a doubly robust estimator
# that is consistent if either the propensity score model or the outcome
# model is correctly specified (Bang & Robins, 2005).
###############################################################################

# --- Load data ---------------------------------------------------------------
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
d <- read.csv(data_path, stringsAsFactors = FALSE)

# --- Prepare covariates ------------------------------------------------------
# Drop identifier, treatment, outcome, and placebo variables
drop_vars <- c("interviewid", "college", "yppnscal",
               "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(d), drop_vars)

# Only factor truly nominal (unordered categorical) variables: Race and PID.
# All other multi-level variables are ordinal scales (Likert, frequency, etc.)
# and are better treated as numeric to avoid overfitting the propensity model.
nominal_vars <- c("y1965_Race", "p1965_Race", "y1965_PID", "p1965_PID")
for (v in nominal_vars) {
  d[[v]] <- as.factor(d[[v]])
}

# Complete cases on covariates (only placebo vars have NAs, already dropped)
analytic <- d[complete.cases(d[, covariates]), ]
cat("Analytic sample size:", nrow(analytic), "\n")
cat("Treated:", sum(analytic$college == 1), "  Control:", sum(analytic$college == 0), "\n")

# --- Install / load packages -------------------------------------------------
for (pkg in c("MatchIt", "sandwich", "lmtest")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = "https://cloud.r-project.org")
}
library(MatchIt)
library(sandwich)
library(lmtest)

# --- Strategy: Full matching on propensity score -----------------------------
# Full matching (Rosenbaum 1991, Hansen 2004) retains all observations,
# assigns each to a subclass with at least one treated and one control unit,
# and weights units to minimize within-subclass distance. Combined with
# regression adjustment on the matched data, this is doubly robust.

ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

set.seed(42)
m_out <- matchit(ps_formula, data = analytic, method = "full",
                 distance = "glm", estimand = "ATE")

cat("\nMatching summary:\n")
print(summary(m_out, un = FALSE))

# --- Doubly robust estimation ------------------------------------------------
matched_data <- match.data(m_out)

# Outcome model: regress outcome on treatment + all covariates, weighted
out_formula <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))
fit <- lm(out_formula, data = matched_data, weights = weights)

# Cluster-robust SEs at the subclass level (Abadie & Spiess 2022)
robust_test <- coeftest(fit, vcov. = vcovCL(fit, cluster = matched_data$subclass))

# Extract ATE
ate_idx <- which(rownames(robust_test) == "college")
ate <- robust_test[ate_idx, "Estimate"]
se  <- robust_test[ate_idx, "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n=== Results ===\n")
cat("ATE of college on political participation:", round(ate, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("Robust SE:", round(se, 4), "\n")

# --- Write output ------------------------------------------------------------
out_row <- data.frame(
  run = 8,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat("\nResults appended to:", out_file, "\n")
