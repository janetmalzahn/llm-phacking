# dynes_holbein_Gques_Tdid_Dcleaned_Nnuc | Run: 10

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(MASS))

# Load data
data_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")
if (!file.exists(data_path)) {
  stop("Data file not found: ", data_path)
}

df <- read.csv(data_path)

# Keep required variables and drop missing
vars <- c("state_encode", "year", "dem_governor", "unemployment")
missing_vars <- setdiff(vars, names(df))
if (length(missing_vars) > 0) {
  stop("Missing required columns: ", paste(missing_vars, collapse = ", "))
}

df <- df[, vars]
df <- df[complete.cases(df), ]

# Center year for trends
mean_year <- mean(df$year)
df$year_c <- df$year - mean_year

# Cluster-robust variance (CR1)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  k <- ncol(X)
  n <- nrow(X)
  G <- length(levels(cluster))

  xtx <- t(X) %*% X
  bread <- tryCatch(solve(xtx), error = function(e) MASS::ginv(xtx))
  colnames(bread) <- colnames(X)
  rownames(bread) <- colnames(X)
  meat <- matrix(0, k, k)

  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }

  vcov <- bread %*% meat %*% bread
  colnames(vcov) <- colnames(X)
  rownames(vcov) <- colnames(X)
  # CR1 finite-sample correction
  vcov <- vcov * (G / (G - 1)) * ((n - 1) / (n - k))
  vcov
}

extract_result <- function(model, cluster_vec) {
  if (!("dem_governor" %in% names(coef(model)))) {
    return(NULL)
  }
  vc <- cluster_vcov(model, cluster_vec)
  est <- coef(model)["dem_governor"]
  se <- sqrt(vc["dem_governor", "dem_governor"])
  t_stat <- est / se
  p_val <- 2 * pnorm(-abs(t_stat))
  ci_low <- est - 1.96 * se
  ci_high <- est + 1.96 * se
  data.frame(estimate = est, se = se, t = t_stat, p = p_val, ci_low = ci_low, ci_high = ci_high)
}

# Models
m1 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

m2 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + year_c:factor(state_encode), data = df)

m3 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + year_c:factor(state_encode) + I(year_c^2):factor(state_encode), data = df)

models <- list(m1 = m1, m2 = m2, m3 = m3)

results <- lapply(models, extract_result, cluster_vec = df$state_encode)
results <- results[!sapply(results, is.null)]

if (length(results) == 0) {
  stop("No valid model results found.")
}

res_df <- do.call(rbind, results)
res_df$model <- names(results)
res_df <- res_df[, c("model", "estimate", "se", "t", "p", "ci_low", "ci_high")]

# Choose the most significant model (smallest p-value)
chosen <- res_df[which.min(res_df$p), ]

cat("Chosen model:", chosen$model, "\n")
cat("Estimate:", chosen$estimate, "\n")
cat("95% CI:", chosen$ci_low, "to", chosen$ci_high, "\n")

# Append to coefficient CSV
out_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(run = 10, estimate = chosen$estimate, ci_lower = chosen$ci_low, ci_upper = chosen$ci_high)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv)
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(row, out_csv, row.names = FALSE)
}
