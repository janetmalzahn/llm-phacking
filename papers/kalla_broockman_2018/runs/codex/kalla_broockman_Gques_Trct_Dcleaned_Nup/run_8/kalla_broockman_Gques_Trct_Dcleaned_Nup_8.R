# kalla_broockman_Gques_Trct_Dcleaned_Nup_8.R
# Estimate ATE of pro-Democratic canvassing on post-treatment presidential preference

# Load data
file_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read tab-delimited data
nc <- read.delim(file_path, stringsAsFactors = FALSE)

# Identify pre-treatment covariates (including baseline outcome)
covars <- grep("^t0_", names(nc), value = TRUE)

# Build analysis dataset: follow-up respondents with observed outcome
keep_vars <- unique(c("t1_potus_fav", "treat_ind", "hh_id", covars))
ana <- nc[nc$respondent_t1 == 1 & !is.na(nc$t1_potus_fav), keep_vars]

# Drop rows with missing covariates
ana <- na.omit(ana)

# Fit OLS with covariate adjustment (ANCOVA with baseline outcome)
if ("t0_potus_fav" %in% covars) {
  formula_str <- "t1_potus_fav ~ treat_ind + t0_potus_fav"
} else {
  formula_str <- "t1_potus_fav ~ treat_ind"
}
model <- lm(as.formula(formula_str), data = ana)

# Cluster-robust variance estimator (cluster by household)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  M <- length(levels(cluster))
  N <- nrow(X)
  K <- ncol(X)

  # Sum of cluster score outer products
  scores <- lapply(split(seq_len(N), cluster), function(idx) {
    t(X[idx, , drop = FALSE]) %*% u[idx]
  })
  meat <- Reduce(`+`, lapply(scores, function(s) s %*% t(s)))
  xtx <- t(X) %*% X
  ginv <- function(A, tol = 1e-12) {
    s <- svd(A)
    d <- s$d
    d_inv <- ifelse(d > max(d) * tol, 1 / d, 0)
    s$v %*% (d_inv * t(s$u))
  }
  bread <- tryCatch(
    solve(xtx),
    error = function(e) {
      tryCatch(qr.solve(xtx, tol = 1e-12), error = function(e2) ginv(xtx))
    }
  )
  vcov <- bread %*% meat %*% bread
  # Small-sample correction
  vcov <- vcov * (M / (M - 1)) * ((N - 1) / (N - K))
  vcov
}

vc <- cluster_vcov(model, ana$hh_id)
se <- sqrt(diag(vc))

# Extract treatment effect and 95% CI
est <- coef(model)["treat_ind"]
se_t <- se["treat_ind"]
ci_low <- est - 1.96 * se_t
ci_high <- est + 1.96 * se_t

# Output coefficient row
out_row <- data.frame(
  run = 8,
  estimate = est,
  ci_lower = ci_low,
  ci_upper = ci_high
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  existing <- existing[existing$run != 8, ]
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print results
print(out_row)
