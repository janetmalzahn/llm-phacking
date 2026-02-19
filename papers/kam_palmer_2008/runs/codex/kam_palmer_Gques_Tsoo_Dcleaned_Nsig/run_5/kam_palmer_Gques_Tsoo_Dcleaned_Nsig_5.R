# Selection on observables estimate: college -> political participation

# Input data (allowed absolute path)
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(data_path, stringsAsFactors = FALSE)

outcome <- "yppnscal"
treat <- "college"

# Covariates: all 1965 youth and parent variables
covariates <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)
covariates <- setdiff(covariates, c(outcome, treat))

# Coerce character/logical to factor; numeric with few unique levels to factor
for (v in covariates) {
  if (is.character(raw[[v]]) || is.logical(raw[[v]])) {
    raw[[v]] <- as.factor(raw[[v]])
  } else if (is.numeric(raw[[v]]) || is.integer(raw[[v]])) {
    u <- unique(raw[[v]][!is.na(raw[[v]])])
    if (length(u) <= 10) {
      raw[[v]] <- as.factor(raw[[v]])
    }
  }
}

# Model formula
fml <- as.formula(paste(outcome, "~", treat, "+", paste(covariates, collapse = " + ")))

# Fit OLS with selection-on-observables covariate adjustment
fit <- lm(fml, data = raw)

# Extract treatment effect and CI
est <- coef(fit)[treat]
ci <- confint(fit, treat, level = 0.95)

# Report
cat("Estimated ATE (college -> yppnscal):", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results
out_row <- data.frame(run = 5, estimate = est, ci_lower = ci[1], ci_upper = ci[2])

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
