# Analysis for Kalla & Broockman 2017 replication - Run 7
# Estimate ATE of pro-Democratic canvassing on post-treatment candidate preference

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df_raw <- read.delim(infile, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents who completed follow-up
if (!"respondent_t1" %in% names(df_raw)) {
  stop("respondent_t1 not found in dataset")
}

df <- df_raw[df_raw$respondent_t1 == 1, , drop = FALSE]

# Basic required variables
required_vars <- c("treat_ind", "t1_potus_fav", "hh_id")
missing_vars <- required_vars[!required_vars %in% names(df)]
if (length(missing_vars) > 0) {
  stop(paste("Missing required variables:", paste(missing_vars, collapse = ", ")))
}

# Select pre-treatment covariates (t0_*)
covars <- grep("^t0_", names(df), value = TRUE)

# Drop covariates with all NA or zero variance
covars <- covars[sapply(covars, function(v) {
  x <- df[[v]]
  if (all(is.na(x))) return(FALSE)
  ux <- unique(x[!is.na(x)])
  length(ux) > 1
})]

# Construct model formula
if (length(covars) > 0) {
  fml <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(covars, collapse = " + ")))
} else {
  fml <- as.formula("t1_potus_fav ~ treat_ind")
}

# Keep complete cases for model variables
model_vars <- all.vars(fml)
model_vars <- unique(c(model_vars, "hh_id"))

cc_idx <- complete.cases(df[, model_vars])
analysis_df <- df[cc_idx, , drop = FALSE]

# Fit OLS
model <- lm(fml, data = analysis_df)

# Cluster-robust variance (CR1) by household
cluster_vcov <- function(model, cluster) {
  coef_full <- coef(model)
  keep <- !is.na(coef_full)
  if (!all(keep)) {
    message("Dropping aliased columns: ", paste(names(coef_full)[!keep], collapse = ", "))
  }
  X <- model.matrix(model)[, keep, drop = FALSE]
  u <- resid(model)
  cluster <- as.factor(cluster)
  M <- length(levels(cluster))
  N <- nrow(X)
  K <- ncol(X)

  XtX_inv <- solve(crossprod(X))
  meat <- matrix(0, K, K)
  for (cl in levels(cluster)) {
    idx <- which(cluster == cl)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }
  scale <- (M / (M - 1)) * ((N - 1) / (N - K))
  vc <- scale * XtX_inv %*% meat %*% XtX_inv
  colnames(vc) <- colnames(X)
  rownames(vc) <- colnames(X)
  vc
}

cluster_id <- analysis_df$hh_id
vcov_cl <- NULL
cluster_df <- length(unique(cluster_id)) - 1
if (length(unique(cluster_id)) > 1) {
  vcov_cl <- cluster_vcov(model, cluster_id)
  se_cl <- sqrt(diag(vcov_cl))
} else {
  vcov_cl <- vcov(model)
  se_cl <- sqrt(diag(vcov_cl))
  cluster_df <- df.residual(model)
}

coef_est <- coef(model)["treat_ind"]
if (is.na(coef_est)) stop("treat_ind coefficient is NA (aliased)")
if (!"treat_ind" %in% names(se_cl)) stop("treat_ind not found in SE vector")
se_est <- se_cl["treat_ind"]

# 95% CI using t distribution with cluster df
crit <- qt(0.975, df = cluster_df)
ci_low <- coef_est - crit * se_est
ci_high <- coef_est + crit * se_est

# Output results
cat("Treatment effect estimate (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("Clusters:", length(unique(cluster_id)), "\n")
cat("N (analysis):", nrow(analysis_df), "\n")

# Append to CSV
out_csv <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(run = 7, estimate = coef_est, conf_low = ci_low, conf_high = ci_high)

if (file.exists(out_csv)) {
  write.table(new_row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
