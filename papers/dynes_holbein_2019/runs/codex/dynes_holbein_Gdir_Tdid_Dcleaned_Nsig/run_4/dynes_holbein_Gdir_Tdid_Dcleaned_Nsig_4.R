# DiD with state and year fixed effects; cluster SEs by state

suppressPackageStartupMessages({
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    install.packages("sandwich", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("lmtest", quietly = TRUE)) {
    install.packages("lmtest", repos = "https://cloud.r-project.org")
  }
  library(sandwich)
  library(lmtest)
})

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure types
if (!is.numeric(df$state_encode)) df$state_encode <- as.numeric(df$state_encode)
if (!is.numeric(df$year)) df$year <- as.numeric(df$year)

# Two-way FE DiD
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust SEs by state
cluster <- df$state_encode
vcov_cl <- sandwich::vcovCL(model, cluster = cluster, type = "HC1")

coef_name <- "dem_governor"
coef_est <- coef(model)[coef_name]
se_est <- sqrt(diag(vcov_cl))[coef_name]

# Degrees of freedom: number of clusters - 1
n_clusters <- length(unique(cluster))
df_t <- max(n_clusters - 1, 1)
t_crit <- qt(0.975, df = df_t)

ci_low <- coef_est - t_crit * se_est
ci_high <- coef_est + t_crit * se_est

# Print estimate and CI
cat(sprintf("Estimate for %s: %0.6f\n", coef_name, coef_est))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_low, ci_high))

# Append results to CSV
out_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 4, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (!file.exists(out_csv)) {
  write.table(row, file = out_csv, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row, file = out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
