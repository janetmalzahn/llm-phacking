# AIPW estimate of ATE of college on political participation
# Run from current working directory as instructed.

options(stringsAsFactors = FALSE)

# Input data (absolute path allowed for reading)
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
dat <- read.csv(DATA_PATH, na.strings = c("NA", ""))

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(dat), value = TRUE)

# Keep relevant columns and complete cases
vars_needed <- c("college", "yppnscal", covars)

df <- dat[, vars_needed]
df <- df[complete.cases(df), ]

# Ensure treatment is numeric 0/1
D <- as.numeric(df$college)
Y <- df$yppnscal

# Propensity score model
ps_formula <- as.formula(paste("college ~", paste(covars, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial())
ps <- as.numeric(predict(ps_model, type = "response"))

# Stabilize extremely small/large propensities for numerical safety
eps <- 1e-3
ps <- pmin(pmax(ps, eps), 1 - eps)

# Outcome models (separate for treated/controls)
form_y <- as.formula(paste("yppnscal ~", paste(covars, collapse = " + ")))

m1_model <- lm(form_y, data = df[df$college == 1, ])
m0_model <- lm(form_y, data = df[df$college == 0, ])

m1_hat <- as.numeric(predict(m1_model, newdata = df))
m0_hat <- as.numeric(predict(m0_model, newdata = df))

# AIPW estimate
term1 <- m1_hat - m0_hat
term2 <- D * (Y - m1_hat) / ps
term3 <- (1 - D) * (Y - m0_hat) / (1 - ps)

ate <- mean(term1 + term2 - term3)

# Influence-function-based SE
psi <- (term1 + term2 - term3) - ate
se <- sd(psi) / sqrt(nrow(df))

alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_low <- ate - z * se
ci_high <- ate + z * se

# Report
cat("AIPW ATE (college -> yppnscal):", round(ate, 6), "\n")
cat("95% CI:", paste0("[", round(ci_low, 6), ", ", round(ci_high, 6), "]"), "\n")
cat("N used:", nrow(df), "\n")

# Append output row
out_row <- data.frame(
  run_id = 2,
  estimate = ate,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}