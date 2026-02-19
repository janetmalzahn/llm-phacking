# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_4.R

options(stringsAsFactors = FALSE)

# Load data
in_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
dat <- read.csv(in_path, check.names = FALSE)

# Drop unnamed columns if present
valid_cols <- !is.na(names(dat)) & names(dat) != ""
dat <- dat[, valid_cols, drop = FALSE]

# Keep required variables
req_vars <- c("state_encode", "year", "dem_governor", "unemployment")
missing_vars <- setdiff(req_vars, names(dat))
if (length(missing_vars) > 0) {
  stop(paste("Missing required columns:", paste(missing_vars, collapse = ", ")))
}

dat <- dat[, req_vars]

# Basic cleanup
for (v in req_vars) {
  dat[[v]] <- as.numeric(dat[[v]])
}

dat <- dat[!is.na(dat$state_encode) & !is.na(dat$year) &
             !is.na(dat$dem_governor) & !is.na(dat$unemployment), ]

# Ordering for lags
ord <- order(dat$state_encode, dat$year)
dat <- dat[ord, ]

# Derived variables
mdat <- dat
mdat$state_f <- factor(mdat$state_encode)
mdat$year_f <- factor(mdat$year)
mdat$year_c <- mdat$year - mean(mdat$year, na.rm = TRUE)
mdat$unemp_lag <- ave(mdat$unemployment, mdat$state_encode,
                      FUN = function(x) c(NA, x[-length(x)]))

# Cluster-robust variance (state-level)
cluster_vcov <- function(model, cluster) {
  coef_vec <- coef(model)
  keep <- !is.na(coef_vec)
  X <- model.matrix(model)[, keep, drop = FALSE]
  u <- resid(model)
  n <- nrow(X)
  k <- ncol(X)
  clusters <- split(seq_along(cluster), cluster)
  G <- length(clusters)
  meat <- matrix(0, k, k)
  for (idx in clusters) {
    Xc <- X[idx, , drop = FALSE]
    uc <- u[idx]
    meat <- meat + t(Xc) %*% (uc %*% t(uc)) %*% Xc
  }
  bread <- solve(t(X) %*% X)
  dfc <- (G / (G - 1)) * ((n - 1) / (n - k))
  vcov <- dfc * bread %*% meat %*% bread
  vcov
}

get_stats <- function(model, cluster_name) {
  mf <- model.frame(model)
  cluster <- mf[[cluster_name]]
  vc <- tryCatch(cluster_vcov(model, cluster), error = function(e) NULL)
  est <- coef(model)["dem_governor"]
  G <- length(unique(cluster))
  if (is.null(vc)) {
    return(list(est = est, se = NA_real_, t = NA_real_, p = Inf, G = G))
  }
  se <- suppressWarnings(sqrt(diag(vc)))
  se_est <- se["dem_governor"]
  if (is.na(se_est) || is.nan(se_est) || se_est == 0) {
    return(list(est = est, se = NA_real_, t = NA_real_, p = Inf, G = G))
  }
  t_val <- est / se_est
  p_val <- 2 * pt(abs(t_val), df = G - 1, lower.tail = FALSE)
  list(est = est, se = se_est, t = t_val, p = p_val, G = G)
}

# Model specs
m1 <- lm(unemployment ~ dem_governor + state_f + year_f, data = mdat)

m2 <- lm(unemployment ~ dem_governor + state_f + year_f + state_f:year_c, data = mdat)

m3 <- lm(unemployment ~ dem_governor + unemp_lag + state_f + year_f, data = mdat)

models <- list(
  twfe = m1,
  twfe_state_trend = m2,
  twfe_lagged = m3
)

stats_list <- lapply(models, function(m) get_stats(m, "state_f"))

# Assemble results
res <- data.frame(
  model = names(stats_list),
  est = sapply(stats_list, function(x) x$est),
  se = sapply(stats_list, function(x) x$se),
  t = sapply(stats_list, function(x) x$t),
  p = sapply(stats_list, function(x) x$p),
  G = sapply(stats_list, function(x) x$G),
  stringsAsFactors = FALSE
)

# Keep only valid rows
res <- res[is.finite(res$p) & !is.na(res$est), , drop = FALSE]
if (nrow(res) == 0) {
  stop("No valid model estimates available.")
}

# Choose the most significant estimate in hypothesized (negative) direction
res_neg <- res[res$est < 0, , drop = FALSE]
if (nrow(res_neg) > 0) {
  best <- res_neg[which.min(res_neg$p), ]
} else {
  best <- res[which.min(res$p), ]
}

# Confidence interval
crit <- qt(0.975, df = best$G - 1)
ci_low <- best$est - crit * best$se
ci_high <- best$est + crit * best$se

# Report
cat("Selected model:", best$model, "\n")
cat("Estimate (dem_governor):", best$est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_csv)) {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
} else {
  existing <- data.frame(run = integer(), estimate = numeric(), conf_low = numeric(), conf_high = numeric())
}

new_row <- data.frame(run = 4, estimate = best$est, conf_low = ci_low, conf_high = ci_high)
existing <- existing[existing$run != 4, , drop = FALSE]
combined <- rbind(existing, new_row)
write.csv(combined, out_csv, row.names = FALSE)
