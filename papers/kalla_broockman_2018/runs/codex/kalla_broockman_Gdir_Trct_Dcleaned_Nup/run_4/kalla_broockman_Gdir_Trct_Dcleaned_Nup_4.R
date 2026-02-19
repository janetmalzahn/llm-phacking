# kalla_broockman_Gdir_Trct_Dcleaned_Nup_4.R
# ATE of persuasive canvassing on post-treatment presidential preference

options(stringsAsFactors = FALSE)

# Load data
in_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

d <- read.delim(in_path)

# Restrict to respondents with follow-up survey
# and to complete cases for outcome, treatment, and covariates
covars_t0 <- grep("^t0_", names(d), value = TRUE)
extra_covars <- c("age", "voted16")

covars <- unique(c(covars_t0, extra_covars))

vars_needed <- unique(c("t1_potus_fav", "treat_ind", "respondent_t1", "hh_id", covars))

# Keep only needed vars to avoid accidental post-treatment adjustment
# (other than the outcome)
keep <- vars_needed[vars_needed %in% names(d)]

d <- d[ , keep]

d <- d[d$respondent_t1 == 1, ]

cc <- complete.cases(d[, c("t1_potus_fav", "treat_ind", covars, "hh_id")])

d <- d[cc, ]

# Fit ANCOVA model with pre-treatment covariates
form <- as.formula(
  paste("t1_potus_fav ~ treat_ind +", paste(covars, collapse = " + "))
)

mod <- lm(form, data = d)

# Cluster-robust variance (CR1) at household level
cluster_vcov_cr1 <- function(model, cluster) {
  X_full <- model.matrix(model)
  # Drop columns that are aliased in the fitted model
  keep <- !is.na(coef(model))
  X <- X_full[, keep, drop = FALSE]
  u <- resid(model)
  n <- nrow(X)
  k <- ncol(X)
  cl <- as.factor(cluster)
  m <- length(levels(cl))

  # Bread
  XtX_inv <- solve(t(X) %*% X)

  # Meat
  S <- matrix(0, nrow = k, ncol = k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Sg <- t(Xg) %*% ug
    S <- S + Sg %*% t(Sg)
  }

  # CR1 finite-sample correction
  scale <- (m / (m - 1)) * ((n - 1) / (n - k))
  V <- scale * XtX_inv %*% S %*% XtX_inv
  colnames(V) <- rownames(V) <- colnames(X)
  return(V)
}

V_cl <- cluster_vcov_cr1(mod, d$hh_id)

# Extract treatment effect
coef_hat <- coef(mod)["treat_ind"]
se_hat <- sqrt(diag(V_cl))["treat_ind"]

df <- length(unique(d$hh_id)) - 1
alpha <- 0.05
crit <- qt(1 - alpha / 2, df = df)
ci_lower <- coef_hat - crit * se_hat
ci_upper <- coef_hat + crit * se_hat

# Print summary to console
cat("Estimated ATE (treat_ind):", coef_hat, "\n")
cat("Cluster-robust SE:", se_hat, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
cat("N (respondents, complete cases):", nrow(d), "\n")
cat("Clusters (hh_id):", length(unique(d$hh_id)), "\n")

# Append results to CSV
out_row <- data.frame(
  run = 4,
  coef = coef_hat,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

if (!file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
