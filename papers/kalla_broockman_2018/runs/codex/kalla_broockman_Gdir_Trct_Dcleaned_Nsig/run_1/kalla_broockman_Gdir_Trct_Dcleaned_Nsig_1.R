# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_1.R
# Estimate ATE of persuasive canvassing on post-treatment POTUS favorability

# Read data
input_path <- "../../../data/NC_Canvass_2016.tab"

dat <- read.delim(input_path, stringsAsFactors = FALSE)

# Keep respondents with follow-up survey
if ("respondent_t1" %in% names(dat)) {
  dat <- dat[dat$respondent_t1 == 1, ]
}

# Ensure required columns exist
required_cols <- c("treat_ind", "t1_potus_fav", "t0_potus_fav", "hh_id")
missing_cols <- setdiff(required_cols, names(dat))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Drop rows with missing outcome or treatment
dat <- dat[!is.na(dat$treat_ind) & !is.na(dat$t1_potus_fav), ]

# Fit OLS with baseline adjustment
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = dat)

# Cluster-robust (CR0) variance by household
cluster_vcov <- function(fit, cluster) {
  X <- model.matrix(fit)
  u <- resid(fit)
  cl <- as.factor(cluster)
  k <- ncol(X)
  XtX_inv <- solve(crossprod(X))
  meat <- matrix(0, nrow = k, ncol = k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + crossprod(Xg, ug) %*% t(crossprod(Xg, ug))
  }
  XtX_inv %*% meat %*% XtX_inv
}

vcov_cl <- cluster_vcov(model, dat$hh_id)
se_cl <- sqrt(diag(vcov_cl))

coef_est <- coef(model)["treat_ind"]
se_est <- se_cl["treat_ind"]

# Degrees of freedom based on number of clusters
G <- length(unique(dat$hh_id))
if (is.na(G) || G < 2) {
  crit <- qnorm(0.975)
} else {
  crit <- qt(0.975, df = G - 1)
}

ci_lower <- coef_est - crit * se_est
ci_upper <- coef_est + crit * se_est

# Report
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_lower, ",", ci_upper, "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
row_out <- data.frame(run = 1, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file)) {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
