# Analysis for kalla_broockman_Gques_Trct_Dcleaned_Nup run 10

# Load data
input_path <- "../../../data/NC_Canvass_2016.tab"
if (!file.exists(input_path)) {
  stop(paste("Input file not found:", input_path))
}

df <- read.delim(input_path, stringsAsFactors = FALSE)

# Keep respondents with observed outcome
if (!("respondent_t1" %in% names(df))) {
  stop("respondent_t1 not found in data")
}
if (!("t1_potus_fav" %in% names(df))) {
  stop("t1_potus_fav not found in data")
}

analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), , drop = FALSE]

# Identify pre-treatment covariates
covars <- grep("^t0_", names(analysis_df), value = TRUE)
# Ensure baseline outcome included if present
if (!("t0_potus_fav" %in% covars) && ("t0_potus_fav" %in% names(analysis_df))) {
  covars <- c("t0_potus_fav", covars)
}
# Remove covariates with all missing or zero variance
valid_covars <- c()
for (v in covars) {
  x <- analysis_df[[v]]
  if (all(is.na(x))) next
  if (is.numeric(x)) {
    if (sd(x, na.rm = TRUE) == 0) next
  }
  valid_covars <- c(valid_covars, v)
}

# Build formula
rhs <- c("treat_ind", valid_covars)
form <- as.formula(paste("t1_potus_fav ~", paste(rhs, collapse = " + ")))

# Fit OLS (ANCOVA)
model <- lm(form, data = analysis_df)

# Cluster-robust variance by household
cluster_vcov <- function(model, cluster) {
  X_full <- model.matrix(model)
  u <- residuals(model)
  coef_full <- coef(model)
  keep <- !is.na(coef_full)
  X <- X_full[, keep, drop = FALSE]
  cl <- as.factor(cluster)
  G <- nlevels(cl)
  N <- nrow(X)
  K <- ncol(X)
  if (G <= 1) stop("Not enough clusters for cluster-robust SE")

  bread <- solve(crossprod(X))
  M <- matrix(0, ncol(X), ncol(X))
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Sg <- crossprod(Xg, ug)
    M <- M + Sg %*% t(Sg)
  }
  # CR1 small sample correction
  adj <- (G / (G - 1)) * ((N - 1) / (N - K))
  V <- adj * (bread %*% M %*% bread)
  list(vcov = V, keep = keep)
}

if (!("hh_id" %in% names(analysis_df))) {
  stop("hh_id not found in data")
}

vcov_out <- cluster_vcov(model, analysis_df$hh_id)
V_cl <- vcov_out$vcov
keep <- vcov_out$keep
coef_full <- coef(model)

# Extract treatment effect
coef_est <- coef_full["treat_ind"]
if (is.na(coef_est)) stop("treat_ind coefficient is NA after model fit")

coef_names <- names(coef_full)[keep]
treat_idx <- which(coef_names == "treat_ind")
se_est <- sqrt(V_cl[treat_idx, treat_idx])

# 95% CI (normal approximation)
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_low <- coef_est - z * se_est
ci_high <- coef_est + z * se_est

# Write results row
out_row <- data.frame(
  run = 10,
  coef = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print key result
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
