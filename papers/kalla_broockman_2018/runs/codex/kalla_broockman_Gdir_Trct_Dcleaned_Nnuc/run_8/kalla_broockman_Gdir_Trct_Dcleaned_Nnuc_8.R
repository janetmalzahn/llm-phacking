# R script for run 8: estimate upper point estimate via most significant model

# Load data
in_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# read.delim handles .tab
raw <- read.delim(in_path, stringsAsFactors = FALSE)

# Restrict to follow-up respondents
if (!"respondent_t1" %in% names(raw)) {
  stop("respondent_t1 not found in data")
}

# Basic checks
required_vars <- c("treat_ind", "t1_potus_fav")
missing_vars <- setdiff(required_vars, names(raw))
if (length(missing_vars) > 0) {
  stop(paste("Missing required variables:", paste(missing_vars, collapse = ", ")))
}

# Identify baseline covariates
covars_all <- grep("^t0_", names(raw), value = TRUE)

# Helper to compute HC2 robust SE
robust_se_hc2 <- function(model) {
  X <- model.matrix(model)
  e <- resid(model)
  h <- hatvalues(model)
  # Avoid division by zero if any leverage = 1
  denom <- pmax(1 - h, .Machine$double.eps)
  w <- (e^2) / denom
  XtX <- t(X) %*% X
  XtX_inv <- tryCatch(
    solve(XtX),
    error = function(e) {
      # Fallback to SVD-based pseudo-inverse when singular
      s <- svd(XtX)
      tol <- max(dim(XtX)) * max(s$d) * 1e-7
      d_inv <- ifelse(s$d > tol, 1 / s$d, 0)
      s$v %*% diag(d_inv) %*% t(s$u)
    }
  )
  meat <- t(X) %*% (w * X)
  vcov <- XtX_inv %*% meat %*% XtX_inv
  sqrt(diag(vcov))
}

# Candidate model specs
specs <- list(
  list(name = "diff_in_means", formula = t1_potus_fav ~ treat_ind),
  list(name = "ancova", formula = t1_potus_fav ~ treat_ind + t0_potus_fav)
)

if (length(covars_all) > 0) {
  # All pre-treatment covariates
  f_all <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(covars_all, collapse = " + ")))
  specs[[length(specs) + 1]] <- list(name = "ancova_all_t0", formula = f_all)
}

results <- list()

for (s in specs) {
  # Use complete cases for variables in the model
  vars <- all.vars(s$formula)
  df <- raw[raw$respondent_t1 == 1, vars, drop = FALSE]
  df <- df[complete.cases(df), , drop = FALSE]
  if (nrow(df) < 20) next

  model <- lm(s$formula, data = df)
  se <- robust_se_hc2(model)

  if (!"treat_ind" %in% names(coef(model))) next
  est <- unname(coef(model)["treat_ind"])
  se_t <- unname(se["treat_ind"])
  t_stat <- est / se_t
  n <- nobs(model)

  results[[length(results) + 1]] <- list(
    name = s$name,
    estimate = est,
    se = se_t,
    t = t_stat,
    n = n,
    model = model
  )
}

if (length(results) == 0) stop("No valid models could be fit.")

# Choose most significant model in positive direction (upper estimate)
# If all t are negative, choose the least negative (closest to zero)
all_t <- sapply(results, function(x) x$t)
idx <- which.max(all_t)
res <- results[[idx]]

# 95% CI using normal approximation
ci_low <- res$estimate - 1.96 * res$se
ci_high <- res$estimate + 1.96 * res$se

# Report
cat("Selected model:", res$name, "\n")
cat("N:", res$n, "\n")
cat("Estimate (treat_ind):", res$estimate, "\n")
cat("Robust SE (HC2):", res$se, "\n")
cat("t-stat:", res$t, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append results to CSV
out_csv <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 8,
  estimate = res$estimate,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
  combined <- rbind(existing, row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(row, out_csv, row.names = FALSE)
}
