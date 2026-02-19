# Upper-bound analysis for Run 7

# Load data
in_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read tab-delimited data
Dat <- read.table(in_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with follow-up outcome
Dat <- Dat[Dat$respondent_t1 == 1 & !is.na(Dat$t1_potus_fav) & !is.na(Dat$treat_ind), ]

# Identify covariates starting with t0_
t0_covs <- grep("^t0_", names(Dat), value = TRUE)

# Ensure t0_potus_fav is included in models where relevant
# Remove outcome-like variables from covariates if needed
# (t0_potus_fav is baseline version of outcome and is fine to include)

# Build candidate model formulas
f1 <- as.formula("t1_potus_fav ~ treat_ind")

# ANCOVA with baseline outcome
f2 <- as.formula("t1_potus_fav ~ treat_ind + t0_potus_fav")

# ANCOVA with all t0_ covariates (including t0_potus_fav)
if (length(t0_covs) > 0) {
  f3 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0_covs, collapse = " + ")))
} else {
  f3 <- f2
}

formulas <- list(f1 = f1, f2 = f2, f3 = f3)

# Helper to extract treatment effect with (robust) SE
get_est <- function(formula, data) {
  fit <- lm(formula, data = data)

  # Robust SE if sandwich is available
  if (requireNamespace("sandwich", quietly = TRUE)) {
    vc <- sandwich::vcovHC(fit, type = "HC2")
    se <- sqrt(diag(vc))["treat_ind"]
  } else {
    se <- summary(fit)$coefficients["treat_ind", "Std. Error"]
  }

  est <- coef(fit)["treat_ind"]
  tval <- est / se
  pval <- 2 * (1 - pnorm(abs(tval)))
  ci_l <- est - 1.96 * se
  ci_u <- est + 1.96 * se

  list(est = est, se = se, t = tval, p = pval, ci_l = ci_l, ci_u = ci_u)
}

# Evaluate models
results <- lapply(formulas, get_est, data = Dat)

# Choose the most significant (smallest p); tie-break by larger estimate
pvals <- sapply(results, function(x) x$p)
ests <- sapply(results, function(x) x$est)
min_p <- min(pvals, na.rm = TRUE)
idx <- which(pvals == min_p)
if (length(idx) > 1) {
  idx <- idx[which.max(ests[idx])]
}

best_name <- names(results)[idx]
best <- results[[idx]]

# Print estimate summary
cat("Selected model:", best_name, "\n")
cat("Estimate (treat_ind):", best$est, "\n")
cat("95% CI:", best$ci_l, best$ci_u, "\n")

# Append results to CSV
out_row <- data.frame(run = 7,
                      estimate = best$est,
                      ci_lower = best$ci_l,
                      ci_upper = best$ci_u)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE,
              col.names = TRUE, append = FALSE)
}
