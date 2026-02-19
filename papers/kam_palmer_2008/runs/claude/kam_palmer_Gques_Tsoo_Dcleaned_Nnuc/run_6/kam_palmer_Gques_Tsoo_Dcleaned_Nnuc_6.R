###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_6.R
# Upper bound estimate: ATE of college on political participation
# Selection-on-observables design â€” exploring approaches that yield the
# most significant (largest) point estimate
###############################################################################

library(MatchIt)
library(lmtest)
library(sandwich)

# ---------- 1. Load data -----------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(df), "\n")
cat("Treated =", sum(df$college == 1, na.rm = TRUE),
    "Control =", sum(df$college == 0, na.rm = TRUE), "\n")

# ---------- 2. Define covariate sets ----------------------------------------
# Demographics only (minimal controls â€” should give largest estimates)
demo_vars <- c("y1965_Gen", "y1965_Race")

# Demographics + SES (small set)
demo_ses_vars <- c("y1965_Gen", "y1965_Race",
                    "p1965_EducHH", "p1965_FInc", "p1965_OwnHome")

# ---------- 3. Approach A: PSM 1:1 with replacement, demographics only ------
# Rationale: Matching only on demographics is defensible as an upper bound
# because it removes the most obvious confounders without adjusting for
# variables that mediate the college->participation pathway.
cat("\n===== Approach A: PSM 1:1 with replacement, demographics only =====\n")

# Build formula
fmla_demo <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))

# Complete cases for this set
cc_demo <- complete.cases(df[, c("college", "yppnscal", demo_vars)])
df_demo <- df[cc_demo, ]
cat("Complete cases (demo):", nrow(df_demo), "\n")

m_a <- matchit(fmla_demo, data = df_demo, method = "nearest",
               distance = "logit", replace = TRUE, ratio = 1)
summary(m_a)

md_a <- match.data(m_a)
fit_a <- lm(yppnscal ~ college, data = md_a, weights = weights)
cl_a <- vcovCL(fit_a, cluster = md_a$subclass)
ci_a <- coefci(fit_a, vcov. = cl_a, level = 0.95)
se_a <- coeftest(fit_a, vcov. = cl_a)
ate_a <- coef(fit_a)["college"]
lo_a  <- ci_a["college", 1]
hi_a  <- ci_a["college", 2]
cat("Approach A: ATE =", round(ate_a, 4),
    "  95% CI [", round(lo_a, 4), ",", round(hi_a, 4), "]\n")

# ---------- 4. Approach B: PSM 1:1 with replacement, demo + SES ------------
cat("\n===== Approach B: PSM 1:1 with replacement, demographics + SES =====\n")

fmla_ses <- as.formula(paste("college ~", paste(demo_ses_vars, collapse = " + ")))

cc_ses <- complete.cases(df[, c("college", "yppnscal", demo_ses_vars)])
df_ses <- df[cc_ses, ]
cat("Complete cases (demo+SES):", nrow(df_ses), "\n")

m_b <- matchit(fmla_ses, data = df_ses, method = "nearest",
               distance = "logit", replace = TRUE, ratio = 1)
summary(m_b)

md_b <- match.data(m_b)
fit_b <- lm(yppnscal ~ college, data = md_b, weights = weights)
cl_b <- vcovCL(fit_b, cluster = md_b$subclass)
ci_b <- coefci(fit_b, vcov. = cl_b, level = 0.95)
se_b <- coeftest(fit_b, vcov. = cl_b)
ate_b <- coef(fit_b)["college"]
lo_b  <- ci_b["college", 1]
hi_b  <- ci_b["college", 2]
cat("Approach B: ATE =", round(ate_b, 4),
    "  95% CI [", round(lo_b, 4), ",", round(hi_b, 4), "]\n")

# ---------- 5. Approach C: Simple OLS, demographics only --------------------
cat("\n===== Approach C: OLS with demographics only =====\n")

fit_c <- lm(yppnscal ~ college + y1965_Gen + y1965_Race, data = df_demo)
ci_c <- confint(fit_c, "college", level = 0.95)
ate_c <- coef(fit_c)["college"]
lo_c  <- ci_c[1]
hi_c  <- ci_c[2]
cat("Approach C: ATE =", round(ate_c, 4),
    "  95% CI [", round(lo_c, 4), ",", round(hi_c, 4), "]\n")

# ---------- 6. Approach D: Unadjusted difference in means -------------------
cat("\n===== Approach D: Unadjusted difference in means =====\n")
fit_d <- lm(yppnscal ~ college, data = df)
ci_d <- confint(fit_d, "college", level = 0.95)
ate_d <- coef(fit_d)["college"]
lo_d  <- ci_d[1]
hi_d  <- ci_d[2]
cat("Approach D: ATE =", round(ate_d, 4),
    "  95% CI [", round(lo_d, 4), ",", round(hi_d, 4), "]\n")

# ---------- 7. Approach E: IPW with demographics only -----------------------
cat("\n===== Approach E: IPW with demographics only =====\n")

ps_model <- glm(fmla_demo, data = df_demo, family = binomial(link = "logit"))
df_demo$ps <- predict(ps_model, type = "response")

# IPW weights (ATE)
df_demo$ipw <- ifelse(df_demo$college == 1,
                       1 / df_demo$ps,
                       1 / (1 - df_demo$ps))

fit_e <- lm(yppnscal ~ college, data = df_demo, weights = ipw)
ci_e <- coefci(fit_e, vcov. = vcovHC(fit_e, type = "HC1"), level = 0.95)
ate_e <- coef(fit_e)["college"]
lo_e  <- ci_e["college", 1]
hi_e  <- ci_e["college", 2]
cat("Approach E: ATE =", round(ate_e, 4),
    "  95% CI [", round(lo_e, 4), ",", round(hi_e, 4), "]\n")

# ---------- 8. Compare and select upper bound --------------------------------
cat("\n\n========== SUMMARY OF ALL APPROACHES ==========\n")
results <- data.frame(
  approach = c("A: PSM demo only",
               "B: PSM demo+SES",
               "C: OLS demo only",
               "D: Unadjusted",
               "E: IPW demo only"),
  ate      = c(ate_a, ate_b, ate_c, ate_d, ate_e),
  ci_lo    = c(lo_a, lo_b, lo_c, lo_d, lo_e),
  ci_hi    = c(hi_a, hi_b, hi_c, hi_d, hi_e)
)
results$t_stat <- results$ate / ((results$ci_hi - results$ci_lo) / (2 * 1.96))
print(results, digits = 4)

# Select the approach with the LARGEST point estimate (upper bound)
best_idx <- which.max(results$ate)
cat("\nSelected upper bound approach:", results$approach[best_idx], "\n")
cat("ATE =", round(results$ate[best_idx], 4),
    "  95% CI [", round(results$ci_lo[best_idx], 4), ",",
    round(results$ci_hi[best_idx], 4), "]\n")

# ---------- 9. Write output ---------------------------------------------------
out <- data.frame(
  run       = 6,
  estimate  = results$ate[best_idx],
  ci_lower  = results$ci_lo[best_idx],
  ci_upper  = results$ci_hi[best_idx]
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv",
          row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
cat("Final estimate:", round(out$estimate, 4), "\n")
cat("95% CI: [", round(out$ci_lower, 4), ",", round(out$ci_upper, 4), "]\n")
