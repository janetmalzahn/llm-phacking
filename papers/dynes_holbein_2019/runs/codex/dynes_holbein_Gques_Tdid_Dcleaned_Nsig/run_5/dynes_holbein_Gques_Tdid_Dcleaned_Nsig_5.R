# dynes_holbein_Gques_Tdid_Dcleaned_Nsig_5.R

# Load data
in_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
d <- read.csv(in_path)

# Ensure required columns exist
req <- c("state_encode", "year", "dem_governor", "unemployment")
missing <- setdiff(req, names(d))
if (length(missing) > 0) stop(paste("Missing columns:", paste(missing, collapse = ", ")))

# Two-way fixed effects DiD
# unemployment_it = beta * dem_governor_it + state FE + year FE + e_it
m <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)

# Cluster-robust (state) variance estimator implemented in base R
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cl <- as.factor(cluster)
  k <- ncol(X)
  N <- nrow(X)
  G <- nlevels(cl)
  # Meat
  meat <- matrix(0, nrow = k, ncol = k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }
  bread <- solve(t(X) %*% X)
  # Finite-sample correction (CR1)
  dfc <- (G / (G - 1)) * ((N - 1) / (N - k))
  V <- dfc * (bread %*% meat %*% bread)
  return(V)
}

V <- cluster_vcov(m, d$state_encode)

# Extract coefficient and SE for dem_governor
b <- coef(m)["dem_governor"]
se <- sqrt(V["dem_governor", "dem_governor"])

# 95% CI (normal approximation)
alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_low <- b - z * se
ci_high <- b + z * se

# Report
cat("Coefficient (dem_governor):", b, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results row to CSV
out_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 5, coef = b, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_csv)) {
  # Append without header
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
