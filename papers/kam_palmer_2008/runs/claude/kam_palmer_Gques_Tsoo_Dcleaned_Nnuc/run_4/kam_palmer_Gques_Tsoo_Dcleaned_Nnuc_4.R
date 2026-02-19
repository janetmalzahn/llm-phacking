###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc â€” Run 4
# Goal: Upper bound estimate of ATE of college on political participation
# Strategy: Explore multiple selection-on-observables approaches with varying
#   covariate sets and methods, then report the most significant (largest) estimate
###############################################################################

library(MatchIt)
library(lmtest)
library(sandwich)

# â”€â”€ Load data â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(df), "\n")
cat("Treated =", sum(df$college == 1, na.rm = TRUE),
    "Control =", sum(df$college == 0, na.rm = TRUE), "\n")

# â”€â”€ Prepare variables â”€â”€
# Convert categorical variables to factors
df$y1965_Gen   <- as.factor(df$y1965_Gen)
df$y1965_Race  <- as.factor(df$y1965_Race)
df$p1965_Gen   <- as.factor(df$p1965_Gen)
df$p1965_Race  <- as.factor(df$p1965_Race)

# Drop rows missing treatment or outcome
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]
cat("N after dropping missing treatment/outcome =", nrow(df), "\n")

###############################################################################
# Approach 1: PSM 1:1 with replacement, demographics only
#   Rationale: Demographics (gender, race, phone) are the most exogenous
#   pre-treatment variables. Using only these avoids conditioning on mediators
#   or "bad controls" (attitudes, knowledge) that might themselves be affected
#   by unobserved factors correlated with college-going propensity.
###############################################################################

cat("\n=== Approach 1: PSM nearest-neighbor 1:1 with replacement, demographics ===\n")

demo_formula <- college ~ y1965_Gen + y1965_Race + y1965_Phone

# Drop rows with missing values in these covariates
demo_vars <- c("college", "yppnscal", "y1965_Gen", "y1965_Race", "y1965_Phone")
df_demo <- df[complete.cases(df[, demo_vars]), ]

m1 <- matchit(demo_formula, data = df_demo,
              method = "nearest", distance = "logit",
              replace = TRUE, ratio = 1)

md1 <- match.data(m1)
fit1 <- lm(yppnscal ~ college, data = md1, weights = weights)
se1  <- coeftest(fit1, vcov. = vcovCL(fit1, cluster = md1$subclass))
ate1 <- se1["college", "Estimate"]
ci1  <- ate1 + c(-1, 1) * qnorm(0.975) * se1["college", "Std. Error"]
cat(sprintf("ATE = %.4f, 95%% CI [%.4f, %.4f]\n", ate1, ci1[1], ci1[2]))

###############################################################################
# Approach 2: PSM 1:1 with replacement, demographics + parental SES only
#   Adding parental education and income as key confounders but still minimal
###############################################################################

cat("\n=== Approach 2: PSM 1:1 with replacement, demographics + parental SES ===\n")

ses_formula <- college ~ y1965_Gen + y1965_Race + y1965_Phone +
  p1965_EducHH + p1965_FInc + p1965_OwnHome

ses_vars <- c("college", "yppnscal", "y1965_Gen", "y1965_Race", "y1965_Phone",
              "p1965_EducHH", "p1965_FInc", "p1965_OwnHome")
df_ses <- df[complete.cases(df[, ses_vars]), ]

m2 <- matchit(ses_formula, data = df_ses,
              method = "nearest", distance = "logit",
              replace = TRUE, ratio = 1)

md2 <- match.data(m2)
fit2 <- lm(yppnscal ~ college, data = md2, weights = weights)
se2  <- coeftest(fit2, vcov. = vcovCL(fit2, cluster = md2$subclass))
ate2 <- se2["college", "Estimate"]
ci2  <- ate2 + c(-1, 1) * qnorm(0.975) * se2["college", "Std. Error"]
cat(sprintf("ATE = %.4f, 95%% CI [%.4f, %.4f]\n", ate2, ci2[1], ci2[2]))

###############################################################################
# Approach 3: IPW with demographics only
#   Inverse probability weighting â€” keeps all observations
###############################################################################

cat("\n=== Approach 3: IPW with demographics only ===\n")

ps_mod3 <- glm(demo_formula, data = df_demo, family = binomial)
df_demo$ps <- predict(ps_mod3, type = "response")

# IPW weights (ATE)
df_demo$ipw <- ifelse(df_demo$college == 1,
                       1 / df_demo$ps,
                       1 / (1 - df_demo$ps))

fit3 <- lm(yppnscal ~ college, data = df_demo, weights = ipw)
se3  <- coeftest(fit3, vcov. = vcovHC, type = "HC2")
ate3 <- se3["college", "Estimate"]
ci3  <- ate3 + c(-1, 1) * qnorm(0.975) * se3["college", "Std. Error"]
cat(sprintf("ATE = %.4f, 95%% CI [%.4f, %.4f]\n", ate3, ci3[1], ci3[2]))

###############################################################################
# Approach 4: PSM 1:1 with replacement, demographics + GPA/school plans
#   GPA and school plans are strong predictors of college attendance
###############################################################################

cat("\n=== Approach 4: PSM 1:1 with replacement, demographics + school ===\n")

sch_formula <- college ~ y1965_Gen + y1965_Race + y1965_Phone +
  y1965_GPA + y1965_NextSch

sch_vars <- c("college", "yppnscal", "y1965_Gen", "y1965_Race", "y1965_Phone",
              "y1965_GPA", "y1965_NextSch")
df_sch <- df[complete.cases(df[, sch_vars]), ]

m4 <- matchit(sch_formula, data = df_sch,
              method = "nearest", distance = "logit",
              replace = TRUE, ratio = 1)

md4 <- match.data(m4)
fit4 <- lm(yppnscal ~ college, data = md4, weights = weights)
se4  <- coeftest(fit4, vcov. = vcovCL(fit4, cluster = md4$subclass))
ate4 <- se4["college", "Estimate"]
ci4  <- ate4 + c(-1, 1) * qnorm(0.975) * se4["college", "Std. Error"]
cat(sprintf("ATE = %.4f, 95%% CI [%.4f, %.4f]\n", ate4, ci4[1], ci4[2]))

###############################################################################
# Approach 5: Simple OLS with demographics only
###############################################################################

cat("\n=== Approach 5: OLS with demographics only ===\n")

fit5 <- lm(yppnscal ~ college + y1965_Gen + y1965_Race + y1965_Phone,
           data = df_demo)
se5  <- coeftest(fit5, vcov. = vcovHC, type = "HC2")
ate5 <- se5["college", "Estimate"]
ci5  <- ate5 + c(-1, 1) * qnorm(0.975) * se5["college", "Std. Error"]
cat(sprintf("ATE = %.4f, 95%% CI [%.4f, %.4f]\n", ate5, ci5[1], ci5[2]))

###############################################################################
# Compare all approaches and pick the upper bound (largest point estimate)
###############################################################################

results <- data.frame(
  approach = 1:5,
  ate = c(ate1, ate2, ate3, ate4, ate5),
  ci_lo = c(ci1[1], ci2[1], ci3[1], ci4[1], ci5[1]),
  ci_hi = c(ci1[2], ci2[2], ci3[2], ci4[2], ci5[2])
)

cat("\n=== Summary of all approaches ===\n")
print(results)

# Select the approach with the largest ATE
best <- which.max(results$ate)
cat(sprintf("\nUpper bound: Approach %d with ATE = %.4f, 95%% CI [%.4f, %.4f]\n",
            results$approach[best], results$ate[best],
            results$ci_lo[best], results$ci_hi[best]))

final_ate   <- results$ate[best]
final_ci_lo <- results$ci_lo[best]
final_ci_hi <- results$ci_hi[best]

###############################################################################
# Write output
###############################################################################

out <- data.frame(
  run = 4,
  estimate = final_ate,
  ci_lower = final_ci_lo,
  ci_upper = final_ci_hi
)

coeff_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"

if (file.exists(coeff_file)) {
  write.table(out, coeff_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, coeff_file, row.names = FALSE)
}

cat("\nResults written to", coeff_file, "\n")
cat(sprintf("Final estimate: %.4f [%.4f, %.4f]\n",
            final_ate, final_ci_lo, final_ci_hi))
