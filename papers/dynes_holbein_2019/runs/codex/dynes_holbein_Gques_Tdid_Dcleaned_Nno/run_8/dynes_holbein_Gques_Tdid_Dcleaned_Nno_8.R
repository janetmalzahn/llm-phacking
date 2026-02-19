# Dynes & Holbein 2019 - DID for unemployment and democratic governor

# Paths
input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
output_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Load data
Dat <- read.csv(input_path)

# Ensure types
Dat$state_encode <- as.factor(Dat$state_encode)
Dat$year <- as.factor(Dat$year)

# DID with state and year fixed effects
model <- lm(unemployment ~ dem_governor + state_encode + year, data = Dat)

# Cluster-robust variance (state-level)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  K <- ncol(X)
  N <- nrow(X)
  M <- length(levels(cluster))
  # Sum of X'u by cluster
  Xu <- X * u
  S <- rowsum(Xu, cluster)
  meat <- t(S) %*% S
  bread <- solve(t(X) %*% X)
  # Finite sample correction
  dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- dfc * (bread %*% meat %*% bread)
  vcov
}

vcov_cl <- cluster_vcov(model, Dat$state_encode)
se_cl <- sqrt(diag(vcov_cl))

# Extract coefficient and 95% CI
coef_name <- "dem_governor"
est <- coef(model)[coef_name]
se <- se_cl[coef_name]
alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_low <- est - z * se
ci_high <- est + z * se

# Report to console
cat(sprintf("Estimate for dem_governor: %.6f\n", est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results
new_row <- data.frame(
  run = 8,
  estimate = est,
  conf_low = ci_low,
  conf_high = ci_high
)

if (file.exists(output_csv)) {
  existing <- read.csv(output_csv)
  combined <- rbind(existing, new_row)
  write.csv(combined, output_csv, row.names = FALSE)
} else {
  write.csv(new_row, output_csv, row.names = FALSE)
}
