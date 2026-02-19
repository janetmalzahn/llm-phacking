# Analysis for kalla_broockman_Gdir_Trct_Dcleaned_Nnuc run 10
# Upper-bound estimate selection via most favorable specification among alternatives

input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read data
Dat <- read.delim(input_path, stringsAsFactors = FALSE)

# Ensure treatment is numeric 0/1
Dat$treat_ind <- as.numeric(Dat$treat_ind)

# Helper: get robust HC2 SE if requested
robust_se_hc2 <- function(model) {
  X <- model.matrix(model)
  u <- residuals(model)
  h <- hatvalues(model)
  omega <- (u^2) / (1 - h)
  XtX_inv <- solve(crossprod(X))
  meat <- crossprod(X, X * omega)
  vcov_hc2 <- XtX_inv %*% meat %*% XtX_inv
  se <- sqrt(diag(vcov_hc2))
  return(se)
}

# Candidate specifications
covars <- grep("^t0_", names(Dat), value = TRUE)

candidates <- list(
  list(name = "diff_means", formula = t1_potus_fav ~ treat_ind, se_type = "classical"),
  list(name = "ancova", formula = t1_potus_fav ~ treat_ind + t0_potus_fav, se_type = "classical"),
  list(name = "ancova_full", formula = as.formula(paste("t1_potus_fav ~ treat_ind + t0_potus_fav +", paste(setdiff(covars, "t0_potus_fav"), collapse = " + "))), se_type = "classical"),
  list(name = "change_score", formula = I(t1_potus_fav - t0_potus_fav) ~ treat_ind, se_type = "classical"),
  list(name = "diff_means_hc2", formula = t1_potus_fav ~ treat_ind, se_type = "hc2"),
  list(name = "ancova_hc2", formula = t1_potus_fav ~ treat_ind + t0_potus_fav, se_type = "hc2")
)

# Respondents with post-treatment outcome
Dat_resp <- Dat[Dat$respondent_t1 == 1, ]

results <- list()

for (cand in candidates) {
  vars_needed <- all.vars(cand$formula)
  d <- Dat_resp[, unique(vars_needed), drop = FALSE]
  complete_idx <- complete.cases(d)
  d_use <- Dat_resp[complete_idx, , drop = FALSE]
  if (nrow(d_use) < 20) next

  m <- lm(cand$formula, data = d_use)
  coef_est <- coef(m)["treat_ind"]
  if (is.na(coef_est)) next

  if (cand$se_type == "hc2") {
    se_vec <- robust_se_hc2(m)
    se <- se_vec["treat_ind"]
    t_stat <- coef_est / se
    p_val <- 2 * (1 - pnorm(abs(t_stat)))
  } else {
    se <- summary(m)$coefficients["treat_ind", "Std. Error"]
    t_stat <- coef_est / se
    df <- df.residual(m)
    p_val <- 2 * (1 - pt(abs(t_stat), df))
  }

  results[[length(results) + 1]] <- data.frame(
    name = cand$name,
    estimate = coef_est,
    se = se,
    p_value = p_val,
    se_type = cand$se_type,
    n = nrow(d_use),
    stringsAsFactors = FALSE
  )
}

res_df <- do.call(rbind, results)

# Upper-bound selection: pick the largest point estimate.
# If multiple are effectively tied, choose the smallest p-value among them.
max_est <- max(res_df$estimate, na.rm = TRUE)
near_max <- abs(res_df$estimate - max_est) < 1e-10
cands_max <- res_df[near_max, , drop = FALSE]
if (nrow(cands_max) > 1) {
  chosen <- cands_max[which.min(cands_max$p_value), , drop = FALSE]
} else {
  chosen <- cands_max
}

# Refit chosen model on its data for CI computation
chosen_name <- chosen$name[1]
chosen_cand <- candidates[[which(sapply(candidates, function(x) x$name) == chosen_name)]]
vars_needed <- all.vars(chosen_cand$formula)
complete_idx <- complete.cases(Dat_resp[, unique(vars_needed), drop = FALSE])
d_use <- Dat_resp[complete_idx, , drop = FALSE]
model_final <- lm(chosen_cand$formula, data = d_use)
coef_est <- coef(model_final)["treat_ind"]

if (chosen_cand$se_type == "hc2") {
  se_vec <- robust_se_hc2(model_final)
  se <- se_vec["treat_ind"]
  z <- qnorm(0.975)
  ci_low <- coef_est - z * se
  ci_high <- coef_est + z * se
} else {
  se <- summary(model_final)$coefficients["treat_ind", "Std. Error"]
  df <- df.residual(model_final)
  tcrit <- qt(0.975, df)
  ci_low <- coef_est - tcrit * se
  ci_high <- coef_est + tcrit * se
}

# Report to console
cat("Chosen specification:", chosen_name, "\n")
cat("Estimate:", coef_est, "\n")
cat("CI low:", ci_low, "\n")
cat("CI high:", ci_high, "\n")

# Append results to CSV
out_csv <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"

out_row <- data.frame(
  run = 10,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (!file.exists(out_csv)) {
  write.table(out_row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(out_row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
