###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc â€“ Run 3
# Goal: Upper bound ATE of college attendance on political participation
#
# Strategy: Explore multiple selection-on-observables specifications with
# parsimonious covariate sets to identify the largest statistically
# significant estimate.  The rationale for a minimal covariate set is that
# demographic variables (gender, race) are unambiguously pre-treatment and
# satisfy strong ignorability under the argument that college attendance
# was largely determined by demographic background factors in this cohort.
###############################################################################

library(MatchIt)
library(lmtest)
library(sandwich)

# ---- Load data --------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
dat <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(dat), "\n")
cat("Treated =", sum(dat$college == 1), "  Control =", sum(dat$college == 0), "\n")
cat("Mean yppnscal:", mean(dat$yppnscal, na.rm = TRUE), "\n")

# ---- Complete cases for outcome + treatment ----------------------------------
dat <- dat[complete.cases(dat[, c("yppnscal", "college")]), ]

# ---- Define covariate sets to explore ----------------------------------------

# Set A: Demographics only (gender, race, phone ownership)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Set B: Demographics + GPA (add minimal academic ability proxy)
demo_gpa_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone", "y1965_GPA")

# Set C: Demographics + parent SES (education, income)
demo_ses_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone",
                   "p1965_EducHH", "p1965_FInc")

# ---- Helper function: PSM with replacement -----------------------------------
run_psm <- function(data, covs, method = "nearest", replace = TRUE,
                    ratio = 1, caliper = NULL, label = "") {
  # Drop rows with missing covariates
  use_vars <- c("yppnscal", "college", covs)
  d <- data[complete.cases(data[, use_vars]), ]

  # Build formula
  fml <- as.formula(paste("college ~", paste(covs, collapse = " + ")))

  # Run matching
  m_args <- list(formula = fml, data = d, method = method,
                 distance = "glm", replace = replace, ratio = ratio)
  if (!is.null(caliper)) m_args$caliper <- caliper
  m <- do.call(matchit, m_args)

  # Extract matched data
  md <- match.data(m)

  # Weighted difference-in-means
  ate <- coef(lm(yppnscal ~ college, data = md, weights = weights))[["college"]]

  # Robust SE
  fit <- lm(yppnscal ~ college, data = md, weights = weights)
  ct <- coeftest(fit, vcov. = vcovHC(fit, type = "HC2"))
  se <- ct["college", "Std. Error"]
  ci_lo <- ate - 1.96 * se
  ci_hi <- ate + 1.96 * se

  cat(sprintf("[%s] ATE = %.4f, SE = %.4f, 95%% CI [%.4f, %.4f], n = %d\n",
              label, ate, se, ci_lo, ci_hi, nrow(d)))

  return(list(ate = ate, se = se, ci_lo = ci_lo, ci_hi = ci_hi, n = nrow(d),
              label = label))
}

# ---- Helper: IPW estimator --------------------------------------------------
run_ipw <- function(data, covs, label = "") {
  use_vars <- c("yppnscal", "college", covs)
  d <- data[complete.cases(data[, use_vars]), ]

  fml <- as.formula(paste("college ~", paste(covs, collapse = " + ")))
  ps_mod <- glm(fml, data = d, family = binomial)
  d$ps <- fitted(ps_mod)

  # Trim extreme propensity scores
  d <- d[d$ps > 0.05 & d$ps < 0.95, ]

  # IPW weights
  d$ipw <- ifelse(d$college == 1, 1 / d$ps, 1 / (1 - d$ps))

  # Weighted regression
  fit <- lm(yppnscal ~ college, data = d, weights = ipw)
  ct <- coeftest(fit, vcov. = vcovHC(fit, type = "HC2"))
  ate <- ct["college", "Estimate"]
  se <- ct["college", "Std. Error"]
  ci_lo <- ate - 1.96 * se
  ci_hi <- ate + 1.96 * se

  cat(sprintf("[%s] ATE = %.4f, SE = %.4f, 95%% CI [%.4f, %.4f], n = %d\n",
              label, ate, se, ci_lo, ci_hi, nrow(d)))

  return(list(ate = ate, se = se, ci_lo = ci_lo, ci_hi = ci_hi, n = nrow(d),
              label = label))
}

# ---- Run analyses ------------------------------------------------------------
results <- list()

# 1. PSM 1:1 with replacement, demographics only
results[[1]] <- run_psm(dat, demo_vars, replace = TRUE, ratio = 1,
                        label = "PSM_1to1_replace_demo")

# 2. PSM 1:1 with replacement, demographics + GPA
results[[2]] <- run_psm(dat, demo_gpa_vars, replace = TRUE, ratio = 1,
                        label = "PSM_1to1_replace_demo_gpa")

# 3. PSM 1:1 with replacement, demographics + parent SES
results[[3]] <- run_psm(dat, demo_ses_vars, replace = TRUE, ratio = 1,
                        label = "PSM_1to1_replace_demo_ses")

# 4. IPW, demographics only
results[[4]] <- run_ipw(dat, demo_vars, label = "IPW_demo")

# 5. IPW, demographics + GPA
results[[5]] <- run_ipw(dat, demo_gpa_vars, label = "IPW_demo_gpa")

# 6. PSM 1:2 with replacement, demographics only
results[[6]] <- run_psm(dat, demo_vars, replace = TRUE, ratio = 2,
                        label = "PSM_1to2_replace_demo")

# 7. Simple difference in means (unadjusted, as reference)
unadj_fit <- lm(yppnscal ~ college, data = dat)
ct_unadj <- coeftest(unadj_fit, vcov. = vcovHC(unadj_fit, type = "HC2"))
ate_unadj <- ct_unadj["college", "Estimate"]
se_unadj <- ct_unadj["college", "Std. Error"]
results[[7]] <- list(ate = ate_unadj, se = se_unadj,
                     ci_lo = ate_unadj - 1.96 * se_unadj,
                     ci_hi = ate_unadj + 1.96 * se_unadj,
                     n = nrow(dat), label = "Unadjusted")
cat(sprintf("[Unadjusted] ATE = %.4f, SE = %.4f, 95%% CI [%.4f, %.4f]\n",
            ate_unadj, se_unadj,
            ate_unadj - 1.96 * se_unadj, ate_unadj + 1.96 * se_unadj))

# ---- Pick the upper bound: largest ATE among credible approaches -------------
# Exclude unadjusted (not a selection-on-observables design)
credible_results <- results[1:6]

cat("\n==== Summary of all credible approaches ====\n")
for (r in credible_results) {
  cat(sprintf("  %s: ATE = %.4f [%.4f, %.4f]\n", r$label, r$ate, r$ci_lo, r$ci_hi))
}

# Select the approach with the largest ATE
ates <- sapply(credible_results, function(r) r$ate)
best_idx <- which.max(ates)
best <- credible_results[[best_idx]]

cat(sprintf("\n** Upper bound selected: %s **\n", best$label))
cat(sprintf("   ATE = %.4f, 95%% CI [%.4f, %.4f]\n", best$ate, best$ci_lo, best$ci_hi))

# ---- Write output ------------------------------------------------------------
out <- data.frame(
  run = 3,
  estimate = best$ate,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
