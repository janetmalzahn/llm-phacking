# Selection on observables analysis for Run 9

# Load data
infile <- "../../../../data/political_socialisation_data.csv"
d <- read.csv(infile)

# Define outcome, treatment, covariates
outcome <- "yppnscal"
treat <- "college"
id_var <- "interviewid"

covars <- setdiff(names(d), c(outcome, treat, id_var))

# Heuristic: treat low-cardinality numeric variables as factors
for (v in covars) {
  if (is.numeric(d[[v]]) || is.integer(d[[v]])) {
    u <- length(unique(d[[v]][!is.na(d[[v]])]))
    if (u > 1 && u <= 10) {
      d[[v]] <- factor(d[[v]])
    }
  }
}

# Fit linear model with all pre-treatment covariates
model_vars <- c(outcome, treat, covars)
analysis_df <- d[, model_vars]
fit <- lm(yppnscal ~ college + ., data = analysis_df, na.action = na.omit)

# Extract coefficient and 95% CI for treatment
est <- unname(coef(fit)[treat])
ci <- confint(fit, treat, level = 0.95)

cat("Treatment effect estimate (college):", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out <- data.frame(run = 9, estimate = est, ci_lower = ci[1], ci_upper = ci[2])
outfile <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"

if (!file.exists(outfile)) {
  write.csv(out, outfile, row.names = FALSE)
} else {
  write.table(out, outfile, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
