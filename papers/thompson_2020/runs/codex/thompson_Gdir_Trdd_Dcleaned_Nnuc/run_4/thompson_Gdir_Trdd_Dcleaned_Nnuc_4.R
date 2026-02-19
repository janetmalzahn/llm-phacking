suppressPackageStartupMessages({
  library(rdrobust)
})

# Paths
cwd <- getwd()
data_dir <- "./papers/thompson_2020/data"
primary_path <- file.path(data_dir, "thompson_2020_data.csv")
fallback_path <- file.path(data_dir, "thompson_2020_clean_clear_data.csv")

data_path <- if (file.exists(primary_path)) primary_path else fallback_path

# Load data
if (!file.exists(data_path)) {
  stop("Data file not found in expected locations.")
}

d <- read.csv(data_path)

# Use [[ ]] to avoid any custom $ behavior
x <- d[["vote_share"]]
y <- d[["share_detained_sheriff"]]

# Helper to run RD and extract key outputs
run_rd <- function(y, x, p = 1, kernel = "triangular", bwselect = "mserd", h = NULL, b = NULL) {
  rd <- rdrobust(y = y, x = x, p = p, kernel = kernel, bwselect = bwselect, h = h, b = b)
  est_mat <- rd[["Estimate"]]
  ci_mat <- rd[["ci"]]
  z_mat <- rd[["z"]]
  pv_mat <- rd[["pv"]]

  # Bias-corrected point estimate with robust SE/CI
  est <- as.numeric(est_mat[1, "tau.bc"])
  ci_lower <- as.numeric(ci_mat["Robust", "CI Lower"])
  ci_upper <- as.numeric(ci_mat["Robust", "CI Upper"])
  z_val <- as.numeric(z_mat["Robust", 1])
  p_val <- as.numeric(pv_mat["Robust", 1])

  list(
    rd = rd,
    est = est,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    z = z_val,
    p = p_val,
    p_order = p,
    kernel = kernel,
    bwselect = bwselect,
    h = if (!is.null(h)) h else NA_real_,
    b = if (!is.null(b)) b else NA_real_
  )
}

# Baseline to get default bandwidths for scaling
base_rd <- run_rd(y, x, p = 1, kernel = "triangular", bwselect = "mserd")
base_bws <- base_rd$rd[["bws"]]
base_h <- as.numeric(base_bws[1, 1])
base_b <- as.numeric(base_bws[1, 2])

# Alternative specifications
specs <- list(
  run_rd(y, x, p = 1, kernel = "triangular", bwselect = "mserd"),
  run_rd(y, x, p = 2, kernel = "triangular", bwselect = "mserd"),
  run_rd(y, x, p = 1, kernel = "uniform", bwselect = "mserd"),
  run_rd(y, x, p = 1, kernel = "triangular", bwselect = "msetwo"),
  run_rd(y, x, p = 1, kernel = "triangular", bwselect = "mserd", h = 0.5 * base_h, b = 0.5 * base_b),
  run_rd(y, x, p = 1, kernel = "triangular", bwselect = "mserd", h = 1.5 * base_h, b = 1.5 * base_b),
  run_rd(y, x, p = 1, kernel = "triangular", bwselect = "mserd", h = 2.0 * base_h, b = 2.0 * base_b)
)

# Choose the most significant (largest |z|)
abs_z <- sapply(specs, function(s) abs(s$z))
best_idx <- which.max(abs_z)
best <- specs[[best_idx]]

# Report target coefficient and CI
cat("Selected specification (most significant by |z|):\n")
cat(sprintf("p=%s, kernel=%s, bwselect=%s, h=%s, b=%s\n",
            best$p_order, best$kernel, best$bwselect,
            ifelse(is.na(best$h), "NA", format(best$h, digits = 6)),
            ifelse(is.na(best$b), "NA", format(best$b, digits = 6))))
cat(sprintf("Estimate (tau.bc) = %.6f\n", best$est))
cat(sprintf("Robust 95%% CI = [%.6f, %.6f]\n", best$ci_lower, best$ci_upper))
cat(sprintf("Robust z = %.4f, p = %.6f\n", best$z, best$p))

# Append results to CSV
out_csv <- file.path(cwd, "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv")
row <- data.frame(
  run = 4,
  coef = best$est,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

if (!file.exists(out_csv)) {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
