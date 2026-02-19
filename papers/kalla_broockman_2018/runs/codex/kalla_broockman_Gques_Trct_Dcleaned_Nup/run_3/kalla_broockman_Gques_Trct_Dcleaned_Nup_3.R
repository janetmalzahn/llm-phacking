data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

d <- read.delim(data_path, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

if (is.factor(d$treat_ind) || is.character(d$treat_ind)) {
  d$treat_ind <- as.numeric(as.character(d$treat_ind))
}
if (is.factor(d$t1_potus_fav) || is.character(d$t1_potus_fav)) {
  d$t1_potus_fav <- as.numeric(as.character(d$t1_potus_fav))
}

d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]
d <- d[!is.na(d$t1_potus_fav) & !is.na(d$treat_ind) & !is.na(d$hh_id), ]

t0_vars <- grep("^t0_", names(d), value = TRUE)
if (length(t0_vars) > 0) {
  keep <- sapply(t0_vars, function(v) {
    x <- d[[v]]
    if (all(is.na(x))) return(FALSE)
    if (is.numeric(x)) {
      return(stats::sd(x, na.rm = TRUE) > 0)
    }
    return(length(unique(x[!is.na(x)])) > 1)
  })
  t0_vars <- t0_vars[keep]
}

rhs <- "treat_ind"
if (length(t0_vars) > 0) {
  rhs <- paste(rhs, paste(t0_vars, collapse = " + "), sep = " + ")
}
fml <- stats::as.formula(paste("t1_potus_fav ~", rhs))

fit <- stats::lm(fml, data = d)

cluster_vcov <- function(model, cluster) {
  X <- stats::model.matrix(model)
  u <- stats::residuals(model)
  cl <- as.factor(cluster)
  M <- length(levels(cl))

  qrX <- qr(X)
  keep <- qrX$pivot[seq_len(qrX$rank)]
  Xk <- X[, keep, drop = FALSE]
  n <- nrow(Xk)
  k <- ncol(Xk)

  meat <- matrix(0, k, k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- Xk[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }
  bread <- solve(t(Xk) %*% Xk)
  vcov_k <- (M / (M - 1)) * ((n - 1) / (n - k)) * bread %*% meat %*% bread

  p <- ncol(X)
  vcov_full <- matrix(NA_real_, p, p)
  vcov_full[keep, keep] <- vcov_k
  colnames(vcov_full) <- colnames(X)
  rownames(vcov_full) <- colnames(X)
  vcov_full
}

vc <- cluster_vcov(fit, d$hh_id)
coef_est <- stats::coef(fit)["treat_ind"]
se <- sqrt(diag(vc))["treat_ind"]
if (is.na(coef_est) || is.na(se)) {
  stop("Treatment indicator was dropped due to collinearity; cannot compute effect.")
}
df <- length(unique(d$hh_id)) - 1
crit <- stats::qt(0.975, df)
ci_low <- coef_est - crit * se
ci_high <- coef_est + crit * se

cat("Treatment effect (ANCOVA with household-clustered SEs)\n")
cat(sprintf("Estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))
cat(sprintf("Clusters: %d\n", length(unique(d$hh_id))))

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 3, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  existing <- tryCatch(read.csv(out_file), error = function(e) NULL)
  if (is.null(existing)) {
    write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
  } else {
    write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
  }
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
}
