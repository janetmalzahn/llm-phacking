# Difference-in-differences with state and year fixed effects

data_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")

panel <- read.csv(data_path)
panel <- panel[complete.cases(panel[, c("state_encode", "year", "dem_governor", "unemployment")]), ]

panel$state_encode <- factor(panel$state_encode)
panel$year <- factor(panel$year)

model <- lm(unemployment ~ dem_governor + state_encode + year, data = panel)

cluster_vcov <- function(mod, cluster) {
  X <- model.matrix(mod)
  u <- residuals(mod)
  cluster <- factor(cluster)
  clusters <- levels(cluster)
  G <- length(clusters)
  N <- nrow(X)
  K <- ncol(X)
  meat <- matrix(0, K, K)
  for (g in clusters) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }
  bread <- solve(t(X) %*% X)
  vcov <- (G / (G - 1)) * ((N - 1) / (N - K)) * bread %*% meat %*% bread
  vcov
}

vcov_cl <- cluster_vcov(model, panel$state_encode)
# Guard against small negative values on the variance diagonal due to numerics
se_cl <- sqrt(pmax(diag(vcov_cl), 0))

est <- unname(coef(model)["dem_governor"])
se <- unname(se_cl["dem_governor"])

G <- length(levels(panel$state_encode))
df <- G - 1
alpha <- 0.05
tcrit <- qt(1 - alpha / 2, df)
ci_low <- est - tcrit * se
ci_high <- est + tcrit * se

out_row <- data.frame(run = 6, estimate = est, conf_low = ci_low, conf_high = ci_high)

out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"
if (file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = TRUE)
}

# Print results for visibility
cat(sprintf("Estimate (dem_governor): %0.6f\n", est))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_low, ci_high))
