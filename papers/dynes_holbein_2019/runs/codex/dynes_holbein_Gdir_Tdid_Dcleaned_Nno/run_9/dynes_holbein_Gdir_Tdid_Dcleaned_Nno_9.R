# Difference-in-differences with state and year fixed effects

# Load data
data_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")
d <- read.csv(data_path)

# Ensure identifiers are treated as factors in FE
# Use lm with full set of fixed effects
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)

# Cluster-robust variance (Arellano) by state
X <- model.matrix(model)
resid <- residuals(model)
cluster <- d$state_encode

clusters <- unique(cluster)
G <- length(clusters)
N <- nrow(X)
K <- ncol(X)

# Meat of sandwich
meat <- matrix(0, nrow = K, ncol = K)
for (g in clusters) {
  idx <- which(cluster == g)
  Xg <- X[idx, , drop = FALSE]
  ug <- resid[idx]
  tmp <- t(Xg) %*% ug
  meat <- meat + (tmp %*% t(tmp))
}

# Bread
XtX_inv <- solve(t(X) %*% X)
V <- XtX_inv %*% meat %*% XtX_inv

# Small sample correction
if (G > 1) {
  V <- V * (G / (G - 1)) * ((N - 1) / (N - K))
}

# Extract coefficient and robust SE for dem_governor
coef_name <- "dem_governor"
beta <- coef(model)[coef_name]
se <- sqrt(diag(V))[coef_name]

# 95% CI using t distribution with G-1 df
alpha <- 0.05
df <- max(G - 1, 1)
crit <- qt(1 - alpha / 2, df = df)
ci_low <- beta - crit * se
ci_high <- beta + crit * se

# Output results to console
cat("dem_governor coefficient:", beta, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(run = 9, estimate = beta, conf_low = ci_low, conf_high = ci_high)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  out <- rbind(existing, new_row)
  write.csv(out, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}
