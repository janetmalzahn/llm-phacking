# Diff-in-differences with state and year fixed effects

# Load required packages
req_pkgs <- c("sandwich")
for (p in req_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required but not installed.", p))
  }
}

# Read data
data_path <- "../../../data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust SE by state
vcov_cl <- sandwich::vcovCL(model, cluster = df$state_encode)

# Extract coefficient and CI
coef_est <- coef(model)["dem_governor"]
se_est <- sqrt(vcov_cl["dem_governor", "dem_governor"])
ci_low <- coef_est - 1.96 * se_est
ci_high <- coef_est + 1.96 * se_est

# Output CSV (append)
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"
out_df <- data.frame(run = 1, estimate = coef_est, ci_lower = ci_low, ci_upper = ci_high)
write.table(out_df, file = out_path, sep = ",", row.names = FALSE,
            col.names = !file.exists(out_path), append = file.exists(out_path))

# Print key result
cat("dem_governor coefficient:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
