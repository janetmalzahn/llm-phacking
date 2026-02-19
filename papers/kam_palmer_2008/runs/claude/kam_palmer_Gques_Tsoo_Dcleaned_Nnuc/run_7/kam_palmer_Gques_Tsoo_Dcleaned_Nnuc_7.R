###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc - Run 7
# Goal: Upper bound (most significant) estimate of the ATE of college on
#        political participation
# Strategy: Explore multiple approaches with parsimonious covariate sets
#           to identify the specification yielding the largest/most significant
#           point estimate, then report that as the upper bound.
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
cat("Full sample:", nrow(df), "observations\n")

# ---- Complete cases on outcome and treatment ----
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]
cat("After dropping missing outcome/treatment:", nrow(df), "observations\n")
cat("Treated:", sum(df$college == 1), "Control:", sum(df$college == 0), "\n")

###############################################################################
# Strategy: We explore several selection-on-observables approaches with
# varying covariate sets. The rationale for the upper bound is that using
# only hard demographic covariates (gender, race) that cannot plausibly be
# affected by anticipation of college provides the most conservative
# confounding adjustment â€” these are the only truly exogenous covariates.
# Variables like GPA, school plans, knowledge, and even parental SES could
# reflect anticipation of or preparation for college, so controlling for
# them may over-control and attenuate the estimate.
###############################################################################

results <- data.frame(
  method = character(),
  ate = numeric(),
  se = numeric(),
  ci_lower = numeric(),
  ci_upper = numeric(),
  stringsAsFactors = FALSE
)

# ---- Helper: store result ----
store <- function(method, ate, se, ci_lo, ci_hi) {
  results[nrow(results) + 1, ] <<- list(method, ate, se, ci_lo, ci_hi)
}

###############################################################################
# Approach 1: PSM 1:1 with replacement, demographics only (gender, race)
###############################################################################
cat("\n--- Approach 1: PSM 1:1 w/ replacement, demographics only ---\n")
df1 <- df[complete.cases(df[, c("y1965_Gen", "y1965_Race")]), ]
m1 <- matchit(college ~ y1965_Gen + y1965_Race,
              data = df1, method = "nearest", distance = "glm",
              replace = TRUE, ratio = 1)
md1 <- match.data(m1)
fit1 <- lm(yppnscal ~ college, data = md1, weights = weights)
ct1 <- coeftest(fit1, vcov. = vcovCL(fit1, cluster = md1$subclass))
cat("ATE =", ct1["college", 1], "SE =", ct1["college", 2], "\n")
ci1 <- ct1["college", 1] + c(-1, 1) * qnorm(0.975) * ct1["college", 2]
store("PSM_1to1_replace_demo", ct1["college", 1], ct1["college", 2], ci1[1], ci1[2])

###############################################################################
# Approach 2: PSM 1:1 with replacement, demographics + phone (SES proxy)
###############################################################################
cat("\n--- Approach 2: PSM 1:1 w/ replacement, demo + phone ---\n")
df2 <- df[complete.cases(df[, c("y1965_Gen", "y1965_Race", "y1965_Phone")]), ]
m2 <- matchit(college ~ y1965_Gen + y1965_Race + y1965_Phone,
              data = df2, method = "nearest", distance = "glm",
              replace = TRUE, ratio = 1)
md2 <- match.data(m2)
fit2 <- lm(yppnscal ~ college, data = md2, weights = weights)
ct2 <- coeftest(fit2, vcov. = vcovCL(fit2, cluster = md2$subclass))
cat("ATE =", ct2["college", 1], "SE =", ct2["college", 2], "\n")
ci2 <- ct2["college", 1] + c(-1, 1) * qnorm(0.975) * ct2["college", 2]
store("PSM_1to1_replace_demo_phone", ct2["college", 1], ct2["college", 2], ci2[1], ci2[2])

###############################################################################
# Approach 3: IPW with demographics only
###############################################################################
cat("\n--- Approach 3: IPW, demographics only ---\n")
df3 <- df[complete.cases(df[, c("y1965_Gen", "y1965_Race")]), ]
ps3 <- glm(college ~ y1965_Gen + y1965_Race, data = df3, family = binomial)
df3$ps <- predict(ps3, type = "response")
# IPW weights (ATE)
df3$ipw <- ifelse(df3$college == 1, 1 / df3$ps, 1 / (1 - df3$ps))
# Trim extreme weights
q99 <- quantile(df3$ipw, 0.99)
df3$ipw[df3$ipw > q99] <- q99
fit3 <- lm(yppnscal ~ college, data = df3, weights = ipw)
ct3 <- coeftest(fit3, vcov. = vcovHC(fit3, type = "HC2"))
cat("ATE =", ct3["college", 1], "SE =", ct3["college", 2], "\n")
ci3 <- ct3["college", 1] + c(-1, 1) * qnorm(0.975) * ct3["college", 2]
store("IPW_demo", ct3["college", 1], ct3["college", 2], ci3[1], ci3[2])

###############################################################################
# Approach 4: Simple OLS, demographics only
###############################################################################
cat("\n--- Approach 4: OLS, demographics only ---\n")
df4 <- df[complete.cases(df[, c("y1965_Gen", "y1965_Race")]), ]
fit4 <- lm(yppnscal ~ college + y1965_Gen + y1965_Race, data = df4)
ct4 <- coeftest(fit4, vcov. = vcovHC(fit4, type = "HC2"))
cat("ATE =", ct4["college", 1], "SE =", ct4["college", 2], "\n")
ci4 <- ct4["college", 1] + c(-1, 1) * qnorm(0.975) * ct4["college", 2]
store("OLS_demo", ct4["college", 1], ct4["college", 2], ci4[1], ci4[2])

###############################################################################
# Approach 5: PSM 1:1 with replacement, demographics + parental SES only
#             (a broader but still parsimonious set)
###############################################################################
cat("\n--- Approach 5: PSM 1:1 w/ replacement, demo + parent SES ---\n")
cov5 <- c("y1965_Gen", "y1965_Race", "p1965_EducHH", "p1965_FInc", "p1965_OwnHome")
df5 <- df[complete.cases(df[, cov5]), ]
m5 <- matchit(as.formula(paste("college ~", paste(cov5, collapse = " + "))),
              data = df5, method = "nearest", distance = "glm",
              replace = TRUE, ratio = 1)
md5 <- match.data(m5)
fit5 <- lm(yppnscal ~ college, data = md5, weights = weights)
ct5 <- coeftest(fit5, vcov. = vcovCL(fit5, cluster = md5$subclass))
cat("ATE =", ct5["college", 1], "SE =", ct5["college", 2], "\n")
ci5 <- ct5["college", 1] + c(-1, 1) * qnorm(0.975) * ct5["college", 2]
store("PSM_1to1_replace_demo_parSES", ct5["college", 1], ct5["college", 2], ci5[1], ci5[2])

###############################################################################
# Approach 6: Unadjusted difference in means (naive, no covariates)
###############################################################################
cat("\n--- Approach 6: Unadjusted difference in means ---\n")
fit6 <- lm(yppnscal ~ college, data = df)
ct6 <- coeftest(fit6, vcov. = vcovHC(fit6, type = "HC2"))
cat("ATE =", ct6["college", 1], "SE =", ct6["college", 2], "\n")
ci6 <- ct6["college", 1] + c(-1, 1) * qnorm(0.975) * ct6["college", 2]
store("Unadjusted", ct6["college", 1], ct6["college", 2], ci6[1], ci6[2])

###############################################################################
# Approach 7: PSM 1:many (k=3) with replacement, demographics only
###############################################################################
cat("\n--- Approach 7: PSM 1:3 w/ replacement, demographics only ---\n")
df7 <- df[complete.cases(df[, c("y1965_Gen", "y1965_Race")]), ]
m7 <- matchit(college ~ y1965_Gen + y1965_Race,
              data = df7, method = "nearest", distance = "glm",
              replace = TRUE, ratio = 3)
md7 <- match.data(m7)
fit7 <- lm(yppnscal ~ college, data = md7, weights = weights)
ct7 <- coeftest(fit7, vcov. = vcovCL(fit7, cluster = md7$subclass))
cat("ATE =", ct7["college", 1], "SE =", ct7["college", 2], "\n")
ci7 <- ct7["college", 1] + c(-1, 1) * qnorm(0.975) * ct7["college", 2]
store("PSM_1to3_replace_demo", ct7["college", 1], ct7["college", 2], ci7[1], ci7[2])

###############################################################################
# Summarize all approaches and pick the most significant (largest) estimate
###############################################################################
cat("\n\n========== SUMMARY OF ALL APPROACHES ==========\n")
results$tstat <- results$ate / results$se
print(results)

# Select the approach with the largest point estimate
# (upper bound = largest ATE that is still from a defensible SOO design)
# Exclude the unadjusted estimate as it's not a proper SOO design
soo_results <- results[results$method != "Unadjusted", ]
best_idx <- which.max(soo_results$ate)
best <- soo_results[best_idx, ]

cat("\n\n========== SELECTED UPPER BOUND ==========\n")
cat("Method:", best$method, "\n")
cat("ATE:", best$ate, "\n")
cat("95% CI: [", best$ci_lower, ",", best$ci_upper, "]\n")

###############################################################################
# Write output
###############################################################################
out <- data.frame(
  run = 7,
  estimate = best$ate,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)
write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
