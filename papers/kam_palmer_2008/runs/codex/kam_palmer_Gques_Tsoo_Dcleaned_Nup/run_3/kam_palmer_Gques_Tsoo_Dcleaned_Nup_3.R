# Selection-on-observables estimate of college effect on political participation
# Prompt ID: kam_palmer_Gques_Tsoo_Dcleaned_Nup | Run: 3

input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path)

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Keep relevant variables and complete cases
vars_needed <- c("yppnscal", "college", covars)

df_sub <- df[, vars_needed]

# Drop rows with missing outcome/treatment/covariates
cc <- complete.cases(df_sub)
df_sub <- df_sub[cc, ]

# Coerce treatment to numeric 0/1 if needed
if (is.factor(df_sub$college)) {
  df_sub$college <- as.numeric(as.character(df_sub$college))
}

# Heuristic: convert low-cardinality numeric covariates to factors
for (v in covars) {
  if (is.numeric(df_sub[[v]]) || is.integer(df_sub[[v]])) {
    u <- unique(df_sub[[v]])
    u <- u[!is.na(u)]
    if (length(u) > 2 && length(u) <= 10) {
      df_sub[[v]] <- factor(df_sub[[v]])
    }
  }
}

# Propensity score model
ps_formula <- as.formula(paste("college ~", paste(covars, collapse = " + ")))
ps_fit <- glm(ps_formula, data = df_sub, family = binomial())
ps <- as.numeric(predict(ps_fit, type = "response"))

# Trim propensity scores to avoid extreme weights
ps <- pmin(pmax(ps, 0.01), 0.99)

# Outcome model
out_formula <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
out_fit <- lm(out_formula, data = df_sub)

# Predicted outcomes under treatment and control
newdata1 <- df_sub
newdata1$college <- 1
newdata0 <- df_sub
newdata0$college <- 0

m1 <- as.numeric(predict(out_fit, newdata = newdata1))
m0 <- as.numeric(predict(out_fit, newdata = newdata0))

# AIPW / doubly robust estimator
Tt <- df_sub$college
Y <- df_sub$yppnscal

psi <- m1 - m0 + (Tt * (Y - m1) / ps) - ((1 - Tt) * (Y - m0) / (1 - ps))
ate <- mean(psi)

# Influence-function based standard error
n <- length(psi)
se <- sqrt(var(psi) / n)
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

# Report
cat("AIPW ATE estimate (college -> yppnscal):", ate, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_row <- data.frame(run = 3, estimate = ate, ci_lower = ci_lower, ci_upper = ci_upper)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

