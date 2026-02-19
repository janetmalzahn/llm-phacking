# Diff-in-diff with state and year fixed effects
library(fixest)

# Paths
in_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data
panel <- read.csv(in_path)

# Estimate two-way fixed effects model
m <- feols(unemployment ~ dem_governor | state_encode + year,
           data = panel,
           cluster = ~state_encode)

# Extract coefficient and 95% CI
coef_est <- coef(m)["dem_governor"]
ci <- confint(m, "dem_governor", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Prepare output row
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 8,
                  estimate = as.numeric(coef_est),
                  conf_low = as.numeric(ci_low),
                  conf_high = as.numeric(ci_high))

# Append or create
if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print key result for logging
print(summary(m))
print(row)
