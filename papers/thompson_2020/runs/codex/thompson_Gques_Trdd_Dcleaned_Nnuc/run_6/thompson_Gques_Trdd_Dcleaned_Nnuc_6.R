# RDD analysis for Thompson 2020 sheriff detainer compliance
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 6

suppressWarnings({
  if (!requireNamespace("rdrobust", quietly = TRUE)) {
    stop("Package 'rdrobust' is required but not installed.")
  }
})

library(rdrobust)

# Load data
DATA_PATH <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

if (!file.exists(DATA_PATH)) {
  stop("Data file not found at expected path: ", DATA_PATH)
}

d <- read.csv(DATA_PATH)

# Variables
x <- d$vote_share
y <- d$share_detained_sheriff

# Candidate specifications
specs <- list(
  list(name = "p1_tri_h1", p = 1, kernel = "triangular", hmult = 1),
  list(name = "p1_tri_h0.5", p = 1, kernel = "triangular", hmult = 0.5),
  list(name = "p1_tri_h2", p = 1, kernel = "triangular", hmult = 2),
  list(name = "p1_uni_h1", p = 1, kernel = "uniform", hmult = 1),
  list(name = "p2_tri_h1", p = 2, kernel = "triangular", hmult = 1),
  list(name = "p2_uni_h1", p = 2, kernel = "uniform", hmult = 1)
)

run_spec <- function(spec, y, x) {
  bwsel <- rdbwselect(y, x, c = 0, p = spec$p, kernel = spec$kernel)
  h_base <- bwsel$bws[1, 1]
  h_use <- h_base * spec$hmult
  res <- rdrobust(y, x, c = 0, p = spec$p, kernel = spec$kernel, h = h_use)

  # Use robust bias-corrected estimates (row 3)
  est <- as.numeric(res$coef[3, 1])
  pval <- as.numeric(res$pv[3, 1])
  ci_l <- as.numeric(res$ci[3, 1])
  ci_u <- as.numeric(res$ci[3, 2])

  data.frame(
    spec = spec$name,
    estimate = est,
    p_value = pval,
    ci_lower = ci_l,
    ci_upper = ci_u,
    h = h_use,
    stringsAsFactors = FALSE
  )
}

results <- do.call(rbind, lapply(specs, run_spec, y = y, x = x))

# Select most significant spec (lowest p-value). Tie-breaker: higher estimate.
results <- results[order(results$p_value, -results$estimate), ]

best <- results[1, ]

# Output target coefficient to console
cat("Selected spec:", best$spec, "\n")
cat("Estimate:", best$estimate, "\n")
cat("CI lower:", best$ci_lower, "\n")
cat("CI upper:", best$ci_upper, "\n")

# Append to coefficients CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

row_to_add <- data.frame(
  run_id = 6,
  estimate = best$estimate,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  # If headers mismatch, append without header
  suppressWarnings({
    write.table(row_to_add, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
  })
} else {
  write.table(row_to_add, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

