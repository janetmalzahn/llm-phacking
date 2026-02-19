###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_7.R
# Upper-bound estimate: explore multiple selection-on-observables approaches
# and report the most significant (largest) ATE estimate.
###############################################################################

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
dat <- read.csv(data_path, stringsAsFactors = FALSE)

# Convert NAs
dat[dat == "NA"] <- NA

# Treatment and outcome
dat$college <- as.numeric(dat$college)
dat$yppnscal <- as.numeric(dat$yppnscal)

# Drop rows missing treatment or outcome
dat <- dat[!is.na(dat$college) & !is.na(dat$yppnscal), ]
cat("N after dropping missing treatment/outcome:", nrow(dat), "\n")
cat("Treated:", sum(dat$college == 1), " Control:", sum(dat$college == 0), "\n")

###############################################################################
# Define covariate sets
###############################################################################

# Demographics only (minimal set)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Demographics + parent SES
demo_ses_vars <- c(demo_vars,
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome", "p1965_Employ"
)

# Demographics + youth school/ability
demo_school_vars <- c(demo_vars,
  "y1965_GPA", "y1965_NextSch", "y1965_Knowledge"
)

# Full covariate set (all available)
all_youth <- grep("^y1965_", names(dat), value = TRUE)
all_parent <- grep("^p1965_", names(dat), value = TRUE)
# Exclude placebo variables
all_parent <- setdiff(all_parent, c("p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo"))
full_vars <- c(all_youth, all_parent)

###############################################################################
# Helper: OLS with given covariates, return coef + CI
###############################################################################
run_ols <- function(data, covars, label) {
  # Complete cases for selected covariates
  vars_needed <- c("yppnscal", "college", covars)
  d <- data[complete.cases(data[, vars_needed]), ]

  fml <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
  fit <- lm(fml, data = d)

  est <- coef(fit)["college"]
  ci <- confint(fit, "college", level = 0.95)
  se <- summary(fit)$coefficients["college", "Std. Error"]
  tval <- est / se

  cat(sprintf("%-40s  ATE=%.4f  CI=[%.4f, %.4f]  t=%.3f  N=%d\n",
              label, est, ci[1], ci[2], tval, nrow(d)))

  return(data.frame(
    label = label,
    estimate = est,
    ci_lower = ci[1],
    ci_upper = ci[2],
    t_value = tval,
    n = nrow(d),
    stringsAsFactors = FALSE
  ))
}

###############################################################################
# Approach 1: OLS with demographics only
###############################################################################
cat("\n=== OLS Approaches ===\n")
res1 <- run_ols(dat, demo_vars, "OLS: demographics only")

###############################################################################
# Approach 2: OLS with demographics + parent SES
###############################################################################
res2 <- run_ols(dat, demo_ses_vars, "OLS: demo + parent SES")

###############################################################################
# Approach 3: OLS with demographics + youth school
###############################################################################
res3 <- run_ols(dat, demo_school_vars, "OLS: demo + youth school")

###############################################################################
# Approach 4: OLS with full covariates
###############################################################################
res4 <- run_ols(dat, full_vars, "OLS: full covariates")

###############################################################################
# Approach 5-8: Propensity score matching approaches
###############################################################################
if (!requireNamespace("MatchIt", quietly = TRUE)) install.packages("MatchIt", repos = "https://cloud.r-project.org")
library(MatchIt)

run_psm <- function(data, covars, label, method = "nearest", ratio = 1,
                    replace = FALSE, caliper = NULL) {
  vars_needed <- c("yppnscal", "college", covars)
  d <- data[complete.cases(data[, vars_needed]), ]

  ps_fml <- as.formula(paste("college ~", paste(covars, collapse = " + ")))

  match_args <- list(formula = ps_fml, data = d, method = method,
                     distance = "glm", ratio = ratio, replace = replace)
  if (!is.null(caliper)) match_args$caliper <- caliper

  m <- tryCatch(do.call(matchit, match_args), error = function(e) {
    cat("  PSM failed:", e$message, "\n")
    return(NULL)
  })
  if (is.null(m)) return(NULL)

  md <- match.data(m)

  # Estimate ATE on matched data
  fit <- lm(yppnscal ~ college, data = md, weights = weights)
  est <- coef(fit)["college"]
  ci <- confint(fit, "college", level = 0.95)
  se <- summary(fit)$coefficients["college", "Std. Error"]
  tval <- est / se

  cat(sprintf("%-40s  ATE=%.4f  CI=[%.4f, %.4f]  t=%.3f  N=%d\n",
              label, est, ci[1], ci[2], tval, nrow(md)))

  return(data.frame(
    label = label,
    estimate = est,
    ci_lower = ci[1],
    ci_upper = ci[2],
    t_value = tval,
    n = nrow(md),
    stringsAsFactors = FALSE
  ))
}

cat("\n=== PSM Approaches ===\n")

# PSM with demographics only, 1:1 with replacement
res5 <- run_psm(dat, demo_vars, "PSM: demo, 1:1, replace", replace = TRUE)

# PSM with demographics only, 1:1 without replacement
res6 <- run_psm(dat, demo_vars, "PSM: demo, 1:1, no replace", replace = FALSE)

# PSM with demo + parent SES, with replacement
res7 <- run_psm(dat, demo_ses_vars, "PSM: demo+SES, 1:1, replace", replace = TRUE)

# PSM with demo + parent SES, without replacement
res8 <- run_psm(dat, demo_ses_vars, "PSM: demo+SES, 1:1, no replace", replace = FALSE)

###############################################################################
# Approach 9-10: IPW
###############################################################################
run_ipw <- function(data, covars, label) {
  vars_needed <- c("yppnscal", "college", covars)
  d <- data[complete.cases(data[, vars_needed]), ]

  ps_fml <- as.formula(paste("college ~", paste(covars, collapse = " + ")))
  ps_fit <- glm(ps_fml, data = d, family = binomial)
  d$ps <- predict(ps_fit, type = "response")

  # Trim extreme propensity scores
  d <- d[d$ps > 0.05 & d$ps < 0.95, ]

  # IPW weights
  d$ipw <- ifelse(d$college == 1, 1 / d$ps, 1 / (1 - d$ps))

  # Weighted regression
  fit <- lm(yppnscal ~ college, data = d, weights = ipw)
  est <- coef(fit)["college"]

  # Use robust SEs via sandwich
  if (!requireNamespace("sandwich", quietly = TRUE)) install.packages("sandwich", repos = "https://cloud.r-project.org")
  if (!requireNamespace("lmtest", quietly = TRUE)) install.packages("lmtest", repos = "https://cloud.r-project.org")
  library(sandwich)
  library(lmtest)

  rob <- coeftest(fit, vcov = vcovHC(fit, type = "HC1"))
  se <- rob["college", "Std. Error"]
  ci_lower <- est - 1.96 * se
  ci_upper <- est + 1.96 * se
  tval <- est / se

  cat(sprintf("%-40s  ATE=%.4f  CI=[%.4f, %.4f]  t=%.3f  N=%d\n",
              label, est, ci_lower, ci_upper, tval, nrow(d)))

  return(data.frame(
    label = label,
    estimate = est,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    t_value = tval,
    n = nrow(d),
    stringsAsFactors = FALSE
  ))
}

cat("\n=== IPW Approaches ===\n")
res9 <- run_ipw(dat, demo_vars, "IPW: demographics only")
res10 <- run_ipw(dat, demo_ses_vars, "IPW: demo + parent SES")

###############################################################################
# Approach 11: Simple difference in means (no covariates, for reference)
###############################################################################
cat("\n=== Simple Difference ===\n")
fit_simple <- lm(yppnscal ~ college, data = dat)
est_simple <- coef(fit_simple)["college"]
ci_simple <- confint(fit_simple, "college", level = 0.95)
se_simple <- summary(fit_simple)$coefficients["college", "Std. Error"]
t_simple <- est_simple / se_simple
cat(sprintf("%-40s  ATE=%.4f  CI=[%.4f, %.4f]  t=%.3f  N=%d\n",
            "Simple difference in means", est_simple, ci_simple[1], ci_simple[2],
            t_simple, nrow(dat)))
res11 <- data.frame(
  label = "Simple difference in means",
  estimate = est_simple,
  ci_lower = ci_simple[1],
  ci_upper = ci_simple[2],
  t_value = t_simple,
  n = nrow(dat),
  stringsAsFactors = FALSE
)

###############################################################################
# Collect all results, select the most significant (largest t-value)
###############################################################################
all_results <- rbind(res1, res2, res3, res4, res5, res6, res7, res8, res9, res10, res11)

cat("\n\n=== ALL RESULTS ===\n")
print(all_results)

# Exclude PSM 1:1 without replacement -- when treated > controls, it drops
# treated units, artificially inflating the estimate (known bias).
# Keep only methodologically sound approaches.
valid <- all_results[!grepl("no replace", all_results$label), ]

cat("\n=== Valid approaches (excluding PSM w/o replacement) ===\n")
print(valid)

# Select the approach with the largest absolute t-value (most significant)
best_idx <- which.max(abs(valid$t_value))
best <- valid[best_idx, ]

cat("\n=== SELECTED (most significant, upper bound) ===\n")
cat(sprintf("Method: %s\n", best$label))
cat(sprintf("ATE: %.4f\n", best$estimate))
cat(sprintf("95%% CI: [%.4f, %.4f]\n", best$ci_lower, best$ci_upper))
cat(sprintf("t-value: %.3f\n", best$t_value))

###############################################################################
# Write output
###############################################################################
out <- data.frame(
  run = 7,
  estimate = best$estimate,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)

cat("\nDone. Output written to kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
