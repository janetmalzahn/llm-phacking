data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(data_path, stringsAsFactors = FALSE)

# Identify covariates (all 1965 variables)
covariates <- setdiff(
  names(df),
  c("interviewid", "college", "yppnscal")
)

# Treat clear categorical demographics as factors
factor_vars <- intersect(c("y1965_Gen", "y1965_Race", "p1965_Gen", "p1965_Race"), covariates)
for (v in factor_vars) {
  df[[v]] <- as.factor(df[[v]])
}

# Build formula and fit selection-on-observables regression
fml <- as.formula(
  paste("yppnscal ~ college +", paste(covariates, collapse = " + "))
)

fit <- lm(fml, data = df, na.action = na.omit)

est <- unname(coef(fit)["college"])
ci <- confint(fit, "college", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Write/append coefficient output
out_row <- data.frame(
  run = 4,
  estimate = est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat("ATE (college):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
