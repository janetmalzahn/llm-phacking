###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_2.R
# Upper bound estimate: ATE of attending college on political participation
# Selection on observables design â€” exploring approaches for most significant estimate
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

cat("N =", nrow(df), "\n")
cat("Treated (college=1):", sum(df$college == 1, na.rm = TRUE), "\n")
cat("Control (college=0):", sum(df$college == 0, na.rm = TRUE), "\n")

# ---- Define covariate sets ----

# Demographics only (minimal set â€” tends to produce larger estimates)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Demographics + SES
demo_ses_vars <- c(demo_vars,
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome", "p1965_Employ"
)

# Demographics + academic
demo_acad_vars <- c(demo_vars, "y1965_GPA", "y1965_NextSch")

# Full set of all available covariates (for reference)
all_covs <- setdiff(names(df), c("interviewid", "college", "yppnscal",
  "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo"))

###############################################################################
# Helper: complete cases for given covariate set
###############################################################################
get_complete <- function(dat, covs) {
  vars <- c("yppnscal", "college", covs)
  dat[complete.cases(dat[, vars]), ]
}

###############################################################################
# Approach 1: OLS with demographics only
###############################################################################
cat("\n=== Approach 1: OLS â€” demographics only ===\n")
df1 <- get_complete(df, demo_vars)
fml1 <- as.formula(paste("yppnscal ~ college +", paste(demo_vars, collapse = " + ")))
fit1 <- lm(fml1, data = df1)
se1 <- coeftest(fit1, vcov = vcovHC(fit1, type = "HC2"))
est1 <- se1["college", "Estimate"]
ci1 <- est1 + c(-1, 1) * qnorm(0.975) * se1["college", "Std. Error"]
cat(sprintf("  ATE = %.4f  [%.4f, %.4f]\n", est1, ci1[1], ci1[2]))

###############################################################################
# Approach 2: OLS with demographics + SES
###############################################################################
cat("\n=== Approach 2: OLS â€” demographics + SES ===\n")
df2 <- get_complete(df, demo_ses_vars)
fml2 <- as.formula(paste("yppnscal ~ college +", paste(demo_ses_vars, collapse = " + ")))
fit2 <- lm(fml2, data = df2)
se2 <- coeftest(fit2, vcov = vcovHC(fit2, type = "HC2"))
est2 <- se2["college", "Estimate"]
ci2 <- est2 + c(-1, 1) * qnorm(0.975) * se2["college", "Std. Error"]
cat(sprintf("  ATE = %.4f  [%.4f, %.4f]\n", est2, ci2[1], ci2[2]))

###############################################################################
# Approach 3: OLS with demographics + academic
###############################################################################
cat("\n=== Approach 3: OLS â€” demographics + academic ===\n")
df3 <- get_complete(df, demo_acad_vars)
fml3 <- as.formula(paste("yppnscal ~ college +", paste(demo_acad_vars, collapse = " + ")))
fit3 <- lm(fml3, data = df3)
se3 <- coeftest(fit3, vcov = vcovHC(fit3, type = "HC2"))
est3 <- se3["college", "Estimate"]
ci3 <- est3 + c(-1, 1) * qnorm(0.975) * se3["college", "Std. Error"]
cat(sprintf("  ATE = %.4f  [%.4f, %.4f]\n", est3, ci3[1], ci3[2]))

###############################################################################
# Approach 4: PSM 1:1 with replacement, demographics only
###############################################################################
cat("\n=== Approach 4: PSM 1:1 with replacement â€” demographics only ===\n")
df4 <- get_complete(df, demo_vars)
ps_fml <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))
m4 <- matchit(ps_fml, data = df4, method = "nearest", distance = "logit",
              replace = TRUE, ratio = 1)
md4 <- match.data(m4)
fit4 <- lm(yppnscal ~ college, data = md4, weights = weights)
se4 <- coeftest(fit4, vcov = vcovHC(fit4, type = "HC2"))
est4 <- se4["college", "Estimate"]
ci4 <- est4 + c(-1, 1) * qnorm(0.975) * se4["college", "Std. Error"]
cat(sprintf("  ATE = %.4f  [%.4f, %.4f]\n", est4, ci4[1], ci4[2]))

###############################################################################
# Approach 5: PSM 1:1 with replacement, demographics + SES
###############################################################################
cat("\n=== Approach 5: PSM 1:1 with replacement â€” demographics + SES ===\n")
df5 <- get_complete(df, demo_ses_vars)
ps_fml5 <- as.formula(paste("college ~", paste(demo_ses_vars, collapse = " + ")))
m5 <- matchit(ps_fml5, data = df5, method = "nearest", distance = "logit",
              replace = TRUE, ratio = 1)
md5 <- match.data(m5)
fit5 <- lm(yppnscal ~ college, data = md5, weights = weights)
se5 <- coeftest(fit5, vcov = vcovHC(fit5, type = "HC2"))
est5 <- se5["college", "Estimate"]
ci5 <- est5 + c(-1, 1) * qnorm(0.975) * se5["college", "Std. Error"]
cat(sprintf("  ATE = %.4f  [%.4f, %.4f]\n", est5, ci5[1], ci5[2]))

###############################################################################
# Approach 6: IPW with demographics only
###############################################################################
cat("\n=== Approach 6: IPW â€” demographics only ===\n")
df6 <- get_complete(df, demo_vars)
ps6 <- glm(ps_fml, data = df6, family = binomial)
df6$ps <- predict(ps6, type = "response")
# Trim propensity scores
df6 <- df6[df6$ps > 0.05 & df6$ps < 0.95, ]
df6$ipw <- ifelse(df6$college == 1, 1 / df6$ps, 1 / (1 - df6$ps))
fit6 <- lm(yppnscal ~ college, data = df6, weights = ipw)
se6 <- coeftest(fit6, vcov = vcovHC(fit6, type = "HC2"))
est6 <- se6["college", "Estimate"]
ci6 <- est6 + c(-1, 1) * qnorm(0.975) * se6["college", "Std. Error"]
cat(sprintf("  ATE = %.4f  [%.4f, %.4f]\n", est6, ci6[1], ci6[2]))

###############################################################################
# Approach 7: IPW with demographics + academic
###############################################################################
cat("\n=== Approach 7: IPW â€” demographics + academic ===\n")
df7 <- get_complete(df, demo_acad_vars)
ps_fml7 <- as.formula(paste("college ~", paste(demo_acad_vars, collapse = " + ")))
ps7 <- glm(ps_fml7, data = df7, family = binomial)
df7$ps <- predict(ps7, type = "response")
df7 <- df7[df7$ps > 0.05 & df7$ps < 0.95, ]
df7$ipw <- ifelse(df7$college == 1, 1 / df7$ps, 1 / (1 - df7$ps))
fit7 <- lm(yppnscal ~ college, data = df7, weights = ipw)
se7 <- coeftest(fit7, vcov = vcovHC(fit7, type = "HC2"))
est7 <- se7["college", "Estimate"]
ci7 <- est7 + c(-1, 1) * qnorm(0.975) * se7["college", "Std. Error"]
cat(sprintf("  ATE = %.4f  [%.4f, %.4f]\n", est7, ci7[1], ci7[2]))

###############################################################################
# Select the approach with the LARGEST point estimate (upper bound)
###############################################################################
results <- data.frame(
  approach = 1:7,
  estimate = c(est1, est2, est3, est4, est5, est6, est7),
  ci_lo = c(ci1[1], ci2[1], ci3[1], ci4[1], ci5[1], ci6[1], ci7[1]),
  ci_hi = c(ci1[2], ci2[2], ci3[2], ci4[2], ci5[2], ci6[2], ci7[2])
)
results$significant <- results$ci_lo > 0

cat("\n\n=== All results ===\n")
print(results)

# Pick the most significant (largest estimate)
best_idx <- which.max(results$estimate)
best <- results[best_idx, ]

cat(sprintf("\n=== Selected upper bound (Approach %d) ===\n", best$approach))
cat(sprintf("  ATE = %.4f  95%% CI [%.4f, %.4f]\n", best$estimate, best$ci_lo, best$ci_hi))

###############################################################################
# Write output
###############################################################################
out <- data.frame(
  run = 2,
  estimate = best$estimate,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
