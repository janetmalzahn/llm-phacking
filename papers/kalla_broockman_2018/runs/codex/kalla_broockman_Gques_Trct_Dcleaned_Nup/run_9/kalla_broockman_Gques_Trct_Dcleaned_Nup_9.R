# Kalla & Broockman 2017 - Run 9
# Estimate ATE of pro-Democratic canvassing on post-treatment presidential candidate preferences

# Read data
DATA_PATH <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

if (!file.exists(DATA_PATH)) {
  stop(paste("Data file not found:", DATA_PATH))
}

df <- read.delim(DATA_PATH, stringsAsFactors = FALSE)

# Identify baseline covariates
covars <- grep("^t0_", names(df), value = TRUE)
# Ensure baseline outcome included (if present)
if (!"t0_potus_fav" %in% covars && "t0_potus_fav" %in% names(df)) {
  covars <- c("t0_potus_fav", covars)
}

# Build model data
keep_vars <- unique(c("t1_potus_fav", "treat_ind", "hh_id", covars))
keep_vars <- keep_vars[keep_vars %in% names(df)]

model_df <- df[, keep_vars]
model_df <- model_df[complete.cases(model_df), ]

if (nrow(model_df) == 0) {
  stop("No complete cases available for analysis.")
}

# Construct formula
rhs <- c("treat_ind", covars)
# Remove any duplicates or missing
rhs <- rhs[rhs %in% names(model_df)]
form <- as.formula(paste("t1_potus_fav ~", paste(rhs, collapse = " + ")))

# Fit OLS
fit <- lm(form, data = model_df)

# Cluster-robust variance (by household)
cluster_vcov <- function(model, cluster) {
  coef_full <- coef(model)
  keep <- !is.na(coef_full)
  X <- model.matrix(model)[, keep, drop = FALSE]
  u <- resid(model)
  cluster <- as.factor(cluster)
  M <- length(levels(cluster))
  N <- nrow(X)
  K <- ncol(X)
  if (M <= 1) {
    stop("Not enough clusters for cluster-robust variance estimation.")
  }
  # Sum of cluster score outer products
  meat <- matrix(0, K, K)
  cluster_idx <- split(seq_len(N), cluster)
  for (idx in cluster_idx) {
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    score <- t(Xg) %*% ug
    meat <- meat + score %*% t(score)
  }
  bread <- qr.solve(t(X) %*% X)
  # Finite-sample correction
  adj <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- adj * bread %*% meat %*% bread
  coef_names <- names(coef_full)[keep]
  dimnames(vcov) <- list(coef_names, coef_names)
  vcov
}

vcov_cl <- cluster_vcov(fit, model_df$hh_id)

# Extract estimate and CI for treatment effect
if (is.na(coef(fit)["treat_ind"])) {
  stop("Treatment indicator was aliased in the model; cannot estimate effect.")
}

coef_est <- coef(fit)["treat_ind"]
se_est <- sqrt(vcov_cl["treat_ind", "treat_ind"])

# Use t distribution with cluster df
cluster_df <- length(unique(model_df$hh_id)) - 1
crit <- qt(0.975, df = cluster_df)
ci_lower <- coef_est - crit * se_est
ci_upper <- coef_est + crit * se_est

# Output results
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("Cluster-robust SE:", se_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
cat("Clusters:", length(unique(model_df$hh_id)), "\n")
cat("N (complete cases):", nrow(model_df), "\n")

# Append to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 9, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

if (!file.exists(out_file)) {
  write.csv(row, out_file, row.names = FALSE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
