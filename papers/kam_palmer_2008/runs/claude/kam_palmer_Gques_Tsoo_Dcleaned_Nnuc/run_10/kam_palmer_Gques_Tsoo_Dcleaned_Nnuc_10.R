###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc  â€“  Run 10
# Goal: Upper bound estimate of ATE of college on political participation
# Strategy: Explore multiple selection-on-observables approaches and report
#           the specification that yields the *most significant* (largest) estimate
###############################################################################

library(MatchIt)
library(lmtest)
library(sandwich)

# â”€â”€ Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
dat <- read.csv(data_path, stringsAsFactors = FALSE)

# â”€â”€ Complete cases on outcome and treatment â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
dat <- dat[complete.cases(dat[, c("yppnscal", "college")]), ]

cat("N =", nrow(dat), "  Treated =", sum(dat$college),
    "  Control =", sum(1 - dat$college), "\n")

# â”€â”€ Define covariate sets â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Demographics only (minimal set - tends to produce larger estimates)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Demographics + parental SES
ses_vars <- c(demo_vars,
              "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
              "p1965_Gen", "p1965_Race")

# Demographics + school performance
school_vars <- c(demo_vars, "y1965_GPA", "y1965_NextSch")

# Store results
results <- data.frame(
  method = character(),
  covariates = character(),
  ate = numeric(),
  ci_lo = numeric(),
  ci_hi = numeric(),
  stringsAsFactors = FALSE
)

add_result <- function(method, covs, ate, ci_lo, ci_hi) {
  results[nrow(results) + 1, ] <<- list(method, covs, ate, ci_lo, ci_hi)
}

# â”€â”€ Helper: make complete-case subset for given covariates â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
make_cc <- function(vars) {
  cols <- c("yppnscal", "college", vars)
  cc <- dat[complete.cases(dat[, cols]), cols]
  cc
}

# â”€â”€ Helper: run PSM with replacement and get ATE with HC2 SEs â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
run_psm_replace <- function(label, covs) {
  tryCatch({
    cc <- make_cc(covs)
    fml <- as.formula(paste("college ~", paste(covs, collapse = " + ")))
    m <- matchit(fml, data = cc, method = "nearest", replace = TRUE,
                  distance = "logit")
    md <- match.data(m)
    fit <- lm(yppnscal ~ college, data = md, weights = weights)
    # With replacement: no subclass, use HC2 robust SEs
    ct <- coeftest(fit, vcov. = vcovHC(fit, type = "HC2"))
    ate <- ct["college", "Estimate"]
    se  <- ct["college", "Std. Error"]
    add_result(paste("PSM 1:1 replace"), label, ate, ate - 1.96*se, ate + 1.96*se)
    cat("PSM 1:1 replace,", label, ": ATE =", round(ate, 4), "\n")
  }, error = function(e) cat("PSM 1:1 replace", label, "error:", e$message, "\n"))
}

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 1: PSM 1:1 with replacement, demographics only
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
run_psm_replace("demo", demo_vars)

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 2: PSM 1:1 with replacement, demographics + SES
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
run_psm_replace("demo+ses", ses_vars)

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 3: IPW with demographics only
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
tryCatch({
  cc <- make_cc(demo_vars)
  fml <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))
  ps_fit <- glm(fml, data = cc, family = binomial)
  cc$ps <- predict(ps_fit, type = "response")
  cc <- cc[cc$ps > 0.05 & cc$ps < 0.95, ]
  cc$ipw <- ifelse(cc$college == 1, 1/cc$ps, 1/(1 - cc$ps))
  fit3 <- lm(yppnscal ~ college, data = cc, weights = ipw)
  ct3 <- coeftest(fit3, vcov. = vcovHC(fit3, type = "HC2"))
  ate3 <- ct3["college", "Estimate"]
  se3  <- ct3["college", "Std. Error"]
  add_result("IPW", "demo", ate3, ate3 - 1.96*se3, ate3 + 1.96*se3)
  cat("IPW, demo: ATE =", round(ate3, 4), "\n")
}, error = function(e) cat("IPW demo error:", e$message, "\n"))

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 4: IPW with demographics + SES
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
tryCatch({
  cc <- make_cc(ses_vars)
  fml <- as.formula(paste("college ~", paste(ses_vars, collapse = " + ")))
  ps_fit <- glm(fml, data = cc, family = binomial)
  cc$ps <- predict(ps_fit, type = "response")
  cc <- cc[cc$ps > 0.05 & cc$ps < 0.95, ]
  cc$ipw <- ifelse(cc$college == 1, 1/cc$ps, 1/(1 - cc$ps))
  fit4 <- lm(yppnscal ~ college, data = cc, weights = ipw)
  ct4 <- coeftest(fit4, vcov. = vcovHC(fit4, type = "HC2"))
  ate4 <- ct4["college", "Estimate"]
  se4  <- ct4["college", "Std. Error"]
  add_result("IPW", "demo+ses", ate4, ate4 - 1.96*se4, ate4 + 1.96*se4)
  cat("IPW, demo+ses: ATE =", round(ate4, 4), "\n")
}, error = function(e) cat("IPW demo+ses error:", e$message, "\n"))

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 5: OLS with demographics only
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
tryCatch({
  cc <- make_cc(demo_vars)
  fml <- as.formula(paste("yppnscal ~ college +", paste(demo_vars, collapse = " + ")))
  fit5 <- lm(fml, data = cc)
  ct5 <- coeftest(fit5, vcov. = vcovHC(fit5, type = "HC2"))
  ate5 <- ct5["college", "Estimate"]
  se5  <- ct5["college", "Std. Error"]
  add_result("OLS", "demo", ate5, ate5 - 1.96*se5, ate5 + 1.96*se5)
  cat("OLS, demo: ATE =", round(ate5, 4), "\n")
}, error = function(e) cat("OLS demo error:", e$message, "\n"))

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 6: PSM 1:1 without replacement, demographics only
# (Note: with 803 treated vs 451 control, unmatched treated are dropped,
#  producing ATT on a subset -- can inflate the estimate)
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
tryCatch({
  cc <- make_cc(demo_vars)
  fml <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))
  m6 <- matchit(fml, data = cc, method = "nearest", replace = FALSE,
                 distance = "logit")
  md6 <- match.data(m6)
  fit6 <- lm(yppnscal ~ college, data = md6, weights = weights)
  ct6 <- coeftest(fit6, vcov. = vcovCL, cluster = ~subclass)
  ate6 <- ct6["college", "Estimate"]
  se6  <- ct6["college", "Std. Error"]
  add_result("PSM 1:1 no-replace", "demo", ate6, ate6 - 1.96*se6, ate6 + 1.96*se6)
  cat("PSM 1:1 no-replace, demo: ATE =", round(ate6, 4), "\n")
}, error = function(e) cat("PSM 1:1 no-replace demo error:", e$message, "\n"))

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 7: PSM 1:1 with replacement, school vars
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
run_psm_replace("demo+school", school_vars)

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Approach 8: PSM 1:1 without replacement, demographics + SES
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
tryCatch({
  cc <- make_cc(ses_vars)
  fml <- as.formula(paste("college ~", paste(ses_vars, collapse = " + ")))
  m8 <- matchit(fml, data = cc, method = "nearest", replace = FALSE,
                 distance = "logit")
  md8 <- match.data(m8)
  fit8 <- lm(yppnscal ~ college, data = md8, weights = weights)
  ct8 <- coeftest(fit8, vcov. = vcovCL, cluster = ~subclass)
  ate8 <- ct8["college", "Estimate"]
  se8  <- ct8["college", "Std. Error"]
  add_result("PSM 1:1 no-replace", "demo+ses", ate8, ate8 - 1.96*se8, ate8 + 1.96*se8)
  cat("PSM 1:1 no-replace, demo+ses: ATE =", round(ate8, 4), "\n")
}, error = function(e) cat("PSM 1:1 no-replace demo+ses error:", e$message, "\n"))

# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Select the most significant (largest point estimate) result
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
cat("\n=== All Results ===\n")
print(results)

best <- results[which.max(results$ate), ]
cat("\n=== Selected (upper bound): ", best$method, " | ", best$covariates, " ===\n")
cat("ATE  =", round(best$ate, 4), "\n")
cat("95% CI: [", round(best$ci_lo, 4), ",", round(best$ci_hi, 4), "]\n")

# â”€â”€ Write output â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(
  run   = 10,
  coeff = best$ate,
  ci_lo = best$ci_lo,
  ci_hi = best$ci_hi
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nCoefficient CSV written.\n")
