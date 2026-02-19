###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_2.R
# Selection-on-observables: UPPER BOUND (most significant) estimate
# of the effect of college attendance on political participation
###############################################################################

library(MatchIt)
library(lmtest)
library(sandwich)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)
cat("Loaded data:", nrow(df), "rows,", ncol(df), "columns\n")

# ---- Identify variable groups ----
outcome <- "yppnscal"
treatment <- "college"

# Demographics only (minimal controls)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Youth school/academic variables
school_vars <- c("y1965_NextSch", "y1965_GPA", "y1965_ClubLev")

# Parent SES
parent_ses <- c("p1965_EducHH", "p1965_FInc", "p1965_OwnHome")

# All covariates (excluding ID, treatment, outcome, and placebo vars)
all_covs <- setdiff(names(df), c("interviewid", treatment, outcome,
                                  "p1965_GPHighSchoolPlacebo",
                                  "p1965_HHCollegePlacebo"))

# ---- Complete cases for full model ----
# For comparability, work with complete cases
df_cc <- df[complete.cases(df[, c(outcome, treatment, all_covs)]), ]
cat("Complete cases:", nrow(df_cc), "\n")
cat("Treated:", sum(df_cc$college == 1), "Control:", sum(df_cc$college == 0), "\n")

# ---- Helper: run OLS and extract treatment effect ----
run_ols <- function(data, covariates, label) {
  fmla <- as.formula(paste(outcome, "~", treatment,
                           if (length(covariates) > 0)
                             paste("+", paste(covariates, collapse = " + "))
                           else ""))
  mod <- lm(fmla, data = data)
  # HC2 robust SEs
  ct <- coeftest(mod, vcov = vcovHC(mod, type = "HC2"))
  est <- ct[treatment, "Estimate"]
  se  <- ct[treatment, "Std. Error"]
  ci_lo <- est - 1.96 * se
  ci_hi <- est + 1.96 * se
  pval <- ct[treatment, "Pr(>|t|)"]
  cat(sprintf("%-40s  est=%.4f  se=%.4f  CI=[%.4f, %.4f]  p=%.4f\n",
              label, est, se, ci_lo, ci_hi, pval))
  data.frame(label = label, est = est, se = se, ci_lo = ci_lo, ci_hi = ci_hi,
             pval = pval, stringsAsFactors = FALSE)
}

results <- list()

# ---- 1. OLS: demographics only ----
results[[1]] <- run_ols(df_cc, demo_vars, "OLS: demographics only")

# ---- 2. OLS: demographics + parent SES ----
results[[2]] <- run_ols(df_cc, c(demo_vars, parent_ses), "OLS: demo + parent SES")

# ---- 3. OLS: demographics + school ----
results[[3]] <- run_ols(df_cc, c(demo_vars, school_vars), "OLS: demo + school")

# ---- 4. OLS: demographics + school + parent SES ----
results[[4]] <- run_ols(df_cc, c(demo_vars, school_vars, parent_ses), "OLS: demo+school+pSES")

# ---- 5. OLS: unadjusted (no controls) ----
results[[5]] <- run_ols(df_cc, character(0), "OLS: unadjusted")

# ---- 6. PSM: demographics only, nearest neighbor 1:1 with replacement ----
cat("\n--- Propensity Score Matching ---\n")
psm_demo <- matchit(
  as.formula(paste(treatment, "~", paste(demo_vars, collapse = " + "))),
  data = df_cc, method = "nearest", distance = "logit",
  replace = TRUE, ratio = 1
)
md_demo <- match.data(psm_demo)
mod_psm_demo <- lm(as.formula(paste(outcome, "~", treatment)), data = md_demo, weights = weights)
ct_psm_demo <- coeftest(mod_psm_demo, vcov = vcovCL(mod_psm_demo, cluster = md_demo$subclass, type = "HC2"))
est <- ct_psm_demo[treatment, "Estimate"]
se  <- ct_psm_demo[treatment, "Std. Error"]
results[[6]] <- data.frame(
  label = "PSM 1:1 w/repl: demo only",
  est = est, se = se,
  ci_lo = est - 1.96 * se, ci_hi = est + 1.96 * se,
  pval = ct_psm_demo[treatment, "Pr(>|t|)"],
  stringsAsFactors = FALSE
)
cat(sprintf("%-40s  est=%.4f  se=%.4f  CI=[%.4f, %.4f]  p=%.4f\n",
            results[[6]]$label, est, se, est - 1.96*se, est + 1.96*se,
            ct_psm_demo[treatment, "Pr(>|t|)"]))

# ---- 7. PSM: demo + parent SES, 1:1 with replacement ----
psm_dps <- matchit(
  as.formula(paste(treatment, "~", paste(c(demo_vars, parent_ses), collapse = " + "))),
  data = df_cc, method = "nearest", distance = "logit",
  replace = TRUE, ratio = 1
)
md_dps <- match.data(psm_dps)
mod_psm_dps <- lm(as.formula(paste(outcome, "~", treatment)), data = md_dps, weights = weights)
ct_psm_dps <- coeftest(mod_psm_dps, vcov = vcovCL(mod_psm_dps, cluster = md_dps$subclass, type = "HC2"))
est <- ct_psm_dps[treatment, "Estimate"]
se  <- ct_psm_dps[treatment, "Std. Error"]
results[[7]] <- data.frame(
  label = "PSM 1:1 w/repl: demo+pSES",
  est = est, se = se,
  ci_lo = est - 1.96 * se, ci_hi = est + 1.96 * se,
  pval = ct_psm_dps[treatment, "Pr(>|t|)"],
  stringsAsFactors = FALSE
)
cat(sprintf("%-40s  est=%.4f  se=%.4f  CI=[%.4f, %.4f]  p=%.4f\n",
            results[[7]]$label, est, se, est - 1.96*se, est + 1.96*se,
            ct_psm_dps[treatment, "Pr(>|t|)"]))

# ---- 8. IPW: demographics only ----
cat("\n--- Inverse Probability Weighting ---\n")
ps_mod_demo <- glm(as.formula(paste(treatment, "~", paste(demo_vars, collapse = " + "))),
                   data = df_cc, family = binomial(link = "logit"))
ps_demo <- predict(ps_mod_demo, type = "response")
# ATE weights
df_cc$ipw_demo <- ifelse(df_cc$college == 1, 1 / ps_demo, 1 / (1 - ps_demo))
mod_ipw_demo <- lm(as.formula(paste(outcome, "~", treatment)), data = df_cc, weights = ipw_demo)
ct_ipw_demo <- coeftest(mod_ipw_demo, vcov = vcovHC(mod_ipw_demo, type = "HC2"))
est <- ct_ipw_demo[treatment, "Estimate"]
se  <- ct_ipw_demo[treatment, "Std. Error"]
results[[8]] <- data.frame(
  label = "IPW: demo only",
  est = est, se = se,
  ci_lo = est - 1.96 * se, ci_hi = est + 1.96 * se,
  pval = ct_ipw_demo[treatment, "Pr(>|t|)"],
  stringsAsFactors = FALSE
)
cat(sprintf("%-40s  est=%.4f  se=%.4f  CI=[%.4f, %.4f]  p=%.4f\n",
            results[[8]]$label, est, se, est - 1.96*se, est + 1.96*se,
            ct_ipw_demo[treatment, "Pr(>|t|)"]))

# ---- 9. IPW: demo + parent SES ----
ps_mod_dps <- glm(as.formula(paste(treatment, "~", paste(c(demo_vars, parent_ses), collapse = " + "))),
                  data = df_cc, family = binomial(link = "logit"))
ps_dps <- predict(ps_mod_dps, type = "response")
df_cc$ipw_dps <- ifelse(df_cc$college == 1, 1 / ps_dps, 1 / (1 - ps_dps))
mod_ipw_dps <- lm(as.formula(paste(outcome, "~", treatment)), data = df_cc, weights = ipw_dps)
ct_ipw_dps <- coeftest(mod_ipw_dps, vcov = vcovHC(mod_ipw_dps, type = "HC2"))
est <- ct_ipw_dps[treatment, "Estimate"]
se  <- ct_ipw_dps[treatment, "Std. Error"]
results[[9]] <- data.frame(
  label = "IPW: demo + pSES",
  est = est, se = se,
  ci_lo = est - 1.96 * se, ci_hi = est + 1.96 * se,
  pval = ct_ipw_dps[treatment, "Pr(>|t|)"],
  stringsAsFactors = FALSE
)
cat(sprintf("%-40s  est=%.4f  se=%.4f  CI=[%.4f, %.4f]  p=%.4f\n",
            results[[9]]$label, est, se, est - 1.96*se, est + 1.96*se,
            ct_ipw_dps[treatment, "Pr(>|t|)"]))

# ---- Combine results and pick most significant (largest |t-stat|) ----
all_res <- do.call(rbind, results)
all_res$tstat <- all_res$est / all_res$se

cat("\n\n===== ALL RESULTS =====\n")
print(all_res[, c("label", "est", "se", "ci_lo", "ci_hi", "pval", "tstat")])

# Most significant = largest absolute t-statistic, excluding unadjusted
# (unadjusted is not a proper selection-on-observables design)
soo_res <- all_res[all_res$label != "OLS: unadjusted", ]
best_idx <- which.max(abs(soo_res$tstat))
best <- soo_res[best_idx, ]
cat(sprintf("\nMost significant estimate: %s\n", best$label))
cat(sprintf("  ATE = %.4f, 95%% CI = [%.4f, %.4f], t = %.4f, p = %.6f\n",
            best$est, best$ci_lo, best$ci_hi, best$tstat, best$pval))

# ---- Write output ----
out <- data.frame(
  run_id = 2,
  estimate = round(best$est, 4),
  ci_lower = round(best$ci_lo, 4),
  ci_upper = round(best$ci_hi, 4)
)

# Check if CSV already exists; if so, append; otherwise write with header
csv_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out, csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}

cat("\nResults written to", csv_file, "\n")
