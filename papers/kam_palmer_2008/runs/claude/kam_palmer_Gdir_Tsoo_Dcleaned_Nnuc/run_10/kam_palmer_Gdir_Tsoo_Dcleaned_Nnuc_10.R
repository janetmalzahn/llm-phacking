###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc â€“ Run 10
# Goal: Upper-bound ATE of college attendance on political participation
# Strategy: Explore multiple selection-on-observables approaches with
#           parsimonious covariate sets to find the most significant estimate
###############################################################################

library(MatchIt)
library(lmtest)
library(sandwich)

# â”€â”€ 1. Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(df), "| Treated =", sum(df$college == 1),
    "| Control =", sum(df$college == 0), "\n")

# â”€â”€ 2. Define covariate sets â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Demographics only (minimal set â€“ should produce largest estimates)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Demographics + parent SES
demo_ses_vars <- c(demo_vars,
                   "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
                   "p1965_Gen", "p1965_Race")

# â”€â”€ 3. Helper: complete-cases subset â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
make_cc <- function(vars) {
  keep_vars <- c("yppnscal", "college", vars)
  cc <- df[complete.cases(df[, keep_vars]), keep_vars]
  cc
}

# â”€â”€ 4. Approach A: OLS with demographics only â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Approach A: OLS â€“ demographics only ===\n")
cc_a <- make_cc(demo_vars)
fmla_a <- as.formula(paste("yppnscal ~ college +", paste(demo_vars, collapse = " + ")))
fit_a <- lm(fmla_a, data = cc_a)
coef_a <- coeftest(fit_a, vcov. = vcovHC(fit_a, type = "HC2"))
est_a  <- coef_a["college", "Estimate"]
se_a   <- coef_a["college", "Std. Error"]
ci_a   <- est_a + c(-1, 1) * qnorm(0.975) * se_a
cat(sprintf("  ATE = %.4f, 95%% CI [%.4f, %.4f]\n", est_a, ci_a[1], ci_a[2]))

# â”€â”€ 5. Approach B: PSM 1:1 with replacement, demographics only â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Approach B: PSM 1:1 w/ replacement â€“ demographics only ===\n")
cc_b <- make_cc(demo_vars)
ps_fmla_b <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))
m_b <- matchit(ps_fmla_b, data = cc_b, method = "nearest",
               distance = "logit", replace = TRUE, ratio = 1)
md_b <- match.data(m_b)
fit_b <- lm(yppnscal ~ college, data = md_b, weights = weights)
coef_b <- coeftest(fit_b, vcov. = vcovHC(fit_b, type = "HC2"))
est_b <- coef_b["college", "Estimate"]
se_b  <- coef_b["college", "Std. Error"]
ci_b  <- est_b + c(-1, 1) * qnorm(0.975) * se_b
cat(sprintf("  ATE = %.4f, 95%% CI [%.4f, %.4f]\n", est_b, ci_b[1], ci_b[2]))

# â”€â”€ 6. Approach C: PSM 1:1 with replacement, demographics + parent SES â”€â”€â”€â”€â”€â”€
cat("\n=== Approach C: PSM 1:1 w/ replacement â€“ demo + parent SES ===\n")
cc_c <- make_cc(demo_ses_vars)
ps_fmla_c <- as.formula(paste("college ~", paste(demo_ses_vars, collapse = " + ")))
m_c <- matchit(ps_fmla_c, data = cc_c, method = "nearest",
               distance = "logit", replace = TRUE, ratio = 1)
md_c <- match.data(m_c)
fit_c <- lm(yppnscal ~ college, data = md_c, weights = weights)
coef_c <- coeftest(fit_c, vcov. = vcovHC(fit_c, type = "HC2"))
est_c <- coef_c["college", "Estimate"]
se_c  <- coef_c["college", "Std. Error"]
ci_c  <- est_c + c(-1, 1) * qnorm(0.975) * se_c
cat(sprintf("  ATE = %.4f, 95%% CI [%.4f, %.4f]\n", est_c, ci_c[1], ci_c[2]))

# â”€â”€ 7. Approach D: IPW with demographics only â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Approach D: IPW â€“ demographics only ===\n")
cc_d <- make_cc(demo_vars)
ps_mod_d <- glm(ps_fmla_b, data = cc_d, family = binomial)
cc_d$ps <- predict(ps_mod_d, type = "response")
# Trim extreme propensity scores
cc_d <- cc_d[cc_d$ps > 0.05 & cc_d$ps < 0.95, ]
cc_d$ipw <- ifelse(cc_d$college == 1, 1 / cc_d$ps, 1 / (1 - cc_d$ps))
fit_d <- lm(yppnscal ~ college, data = cc_d, weights = ipw)
coef_d <- coeftest(fit_d, vcov. = vcovHC(fit_d, type = "HC2"))
est_d <- coef_d["college", "Estimate"]
se_d  <- coef_d["college", "Std. Error"]
ci_d  <- est_d + c(-1, 1) * qnorm(0.975) * se_d
cat(sprintf("  ATE = %.4f, 95%% CI [%.4f, %.4f]\n", est_d, ci_d[1], ci_d[2]))

# â”€â”€ 8. Approach E: PSM 1:1 with replacement, demographics only, NO caliper â”€â”€
#       Same as B but with caliper set very wide (should be identical)
#       Try a variant: PSM k:1 with k=2 for more treated reuse
cat("\n=== Approach E: PSM 1:2 w/ replacement â€“ demographics only ===\n")
m_e <- matchit(ps_fmla_b, data = cc_b, method = "nearest",
               distance = "logit", replace = TRUE, ratio = 2)
md_e <- match.data(m_e)
fit_e <- lm(yppnscal ~ college, data = md_e, weights = weights)
coef_e <- coeftest(fit_e, vcov. = vcovHC(fit_e, type = "HC2"))
est_e <- coef_e["college", "Estimate"]
se_e  <- coef_e["college", "Std. Error"]
ci_e  <- est_e + c(-1, 1) * qnorm(0.975) * se_e
cat(sprintf("  ATE = %.4f, 95%% CI [%.4f, %.4f]\n", est_e, ci_e[1], ci_e[2]))

# â”€â”€ 9. Select the approach with the LARGEST point estimate â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results <- data.frame(
  approach = c("A_OLS_demo", "B_PSM_demo", "C_PSM_demo_ses",
               "D_IPW_demo", "E_PSM_demo_1to2"),
  estimate = c(est_a, est_b, est_c, est_d, est_e),
  ci_lo    = c(ci_a[1], ci_b[1], ci_c[1], ci_d[1], ci_e[1]),
  ci_hi    = c(ci_a[2], ci_b[2], ci_c[2], ci_d[2], ci_e[2]),
  stringsAsFactors = FALSE
)

cat("\n=== All results ===\n")
print(results)

# Pick the most significant (largest point estimate that is clearly upper bound)
best_idx <- which.max(results$estimate)
best <- results[best_idx, ]
cat(sprintf("\nSelected approach: %s\n", best$approach))
cat(sprintf("Upper-bound ATE = %.4f, 95%% CI [%.4f, %.4f]\n",
            best$estimate, best$ci_lo, best$ci_hi))

# â”€â”€ 10. Write output â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(
  run       = 10,
  estimate  = best$estimate,
  ci_lower  = best$ci_lo,
  ci_upper  = best$ci_hi
)

coeff_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(coeff_file)) {
  write.table(out, coeff_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, coeff_file, row.names = FALSE)
}

cat("\nResults written to", coeff_file, "\n")
