# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc | Run: 2

suppressPackageStartupMessages({
  library(sandwich)
  library(lmtest)
})

data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

d <- read.csv(data_path)

# Prepare variables
# State and year fixed effects are included via factors in the models

d$state_encode <- factor(d$state_encode)
d$year <- factor(d$year)

d$year_num <- as.integer(as.character(d$year))

fit_model <- function(formula, data, cluster_var) {
  m <- lm(formula, data = data)
  vc <- sandwich::vcovCL(m, cluster = data[[cluster_var]])
  ct <- lmtest::coeftest(m, vcov. = vc)
  est <- ct["dem_governor", "Estimate"]
  se <- ct["dem_governor", "Std. Error"]
  t_stat <- est / se
  ci <- est + c(-1, 1) * 1.96 * se
  list(model = m, estimate = est, se = se, t = t_stat, ci_lower = ci[1], ci_upper = ci[2])
}

# Specification A: Two-way fixed effects
spec_a <- fit_model(
  unemployment ~ dem_governor + state_encode + year,
  data = d,
  cluster_var = "state_encode"
)

# Specification B: Two-way fixed effects with state-specific linear trends
spec_b <- fit_model(
  unemployment ~ dem_governor + state_encode + year + state_encode:year_num,
  data = d,
  cluster_var = "state_encode"
)

# Specification C: Two-way fixed effects on post-1980 sample
spec_c <- fit_model(
  unemployment ~ dem_governor + state_encode + year,
  data = subset(d, year_num >= 1980),
  cluster_var = "state_encode"
)

specs <- list(
  A = spec_a,
  B = spec_b,
  C = spec_c
)

# Upper-bound estimate: select the model with the highest point estimate
estimates <- sapply(specs, function(x) x$estimate)
selected_name <- names(which.max(estimates))
selected <- specs[[selected_name]]

# Output row
out_row <- data.frame(
  run = 2,
  estimate = selected$estimate,
  ci_lower = selected$ci_lower,
  ci_upper = selected$ci_upper
)

out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(out_row, out_path, row.names = FALSE)
}

# Print summary to console
cat("Selected specification:", selected_name, "\n")
cat("Estimate:", selected$estimate, "\n")
cat("95% CI:", selected$ci_lower, selected$ci_upper, "\n")
