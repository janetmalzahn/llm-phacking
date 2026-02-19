## kam_palmer_Gques_Tsoo_Dcleaned_Nsig_9.R
## Selection-on-observables: Propensity Score Matching
## Estimate ATE of college attendance on political participation (yppnscal)

library(MatchIt)
library(lmtest)
library(sandwich)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
dat <- read.csv(data_path, stringsAsFactors = FALSE)

# ---- Identify covariates ----
# Use demographic and socioeconomic pre-treatment covariates as matching variables.
# These are the core confounders: family SES, parental education, gender, race,
# academic performance, school plans, and parental political engagement.
covariates <- c(
  # Youth demographics & academic
  "y1965_Gen", "y1965_Race", "y1965_GPA", "y1965_NextSch", "y1965_Phone",
  # Parent SES
  "p1965_EducHH", "p1965_EducW", "p1965_FInc", "p1965_HHInc",
  "p1965_OwnHome", "p1965_Employ",
  # Parent demographics
  "p1965_Gen", "p1965_Race"
)

# ---- Prepare data: complete cases on treatment, outcome, and covariates ----
vars_needed <- c("college", "yppnscal", covariates)
dat_cc <- dat[complete.cases(dat[, vars_needed]), ]
cat("Complete cases:", nrow(dat_cc), "\n")
cat("Treated:", sum(dat_cc$college == 1), "  Control:", sum(dat_cc$college == 0), "\n")

# ---- Propensity Score Matching: 1:1 with replacement ----
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

m_out <- matchit(ps_formula,
                 data = dat_cc,
                 method = "nearest",
                 distance = "logit",
                 replace = TRUE,
                 estimand = "ATT")

summary(m_out)

# ---- Estimate ATE from matched data ----
m_data <- match.data(m_out)

# Weighted regression on matched data
fit <- lm(yppnscal ~ college, data = m_data, weights = weights)
robust <- coeftest(fit, vcov. = vcovCL, cluster = m_data$subclass)

ate <- robust["college", "Estimate"]
se  <- robust["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n===== RESULTS =====\n")
cat("ATE of college on political participation:", round(ate, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("p-value:", robust["college", "Pr(>|t|)"], "\n")

# ---- Write results to CSV ----
out <- data.frame(
  run = 9,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  write.table(out, out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, out_file, row.names = FALSE)
}

cat("Results written to", out_file, "\n")
