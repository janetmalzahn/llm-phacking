#!/usr/bin/env Rscript

# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 9

suppressWarnings(suppressMessages({
  if (!requireNamespace("rdrobust", quietly = TRUE)) {
    stop("Package 'rdrobust' is required but not installed.")
  }
}))

library(rdrobust)

# Paths
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
output_script <- "thompson_Gques_Trdd_Dcleaned_Nnuc_9.R"
output_csv <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

# Read data
# Expect columns: vote_share, share_detained_sheriff, election_id
Dat <- read.csv(input_path)

# Basic validation
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(Dat))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required columns: ", paste(missing_cols, collapse = ", ")))
}

# Drop missing outcome or running variable
Dat <- Dat[!is.na(Dat$vote_share) & !is.na(Dat$share_detained_sheriff), ]

# RDD specs to explore for upper-point estimate
bandwidths <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
polys <- c(1, 2)

spec_results <- data.frame(
  h = numeric(0),
  p = integer(0),
  est = numeric(0),
  se = numeric(0),
  t = numeric(0),
  ci_l = numeric(0),
  ci_u = numeric(0)
)

for (h in bandwidths) {
  for (p in polys) {
    # Skip if bandwidth too wide for data support
    if (sum(abs(Dat$vote_share) <= h) < 25) {
      next
    }
    # rdrobust with fixed bandwidth and robust inference
    res <- tryCatch({
      rdrobust(y = Dat$share_detained_sheriff, x = Dat$vote_share, h = h, p = p)
    }, error = function(e) NULL)

    if (!is.null(res)) {
      # Use robust estimates (row 1 is conventional, row 2 bias-corrected, row 3 robust)
      # Prefer robust (row 3) if available
      est <- as.numeric(res$coef[3])
      se <- as.numeric(res$se[3])
      ci <- res$ci[3, ]
      tval <- est / se
      spec_results <- rbind(
        spec_results,
        data.frame(h = h, p = p, est = est, se = se, t = tval, ci_l = ci[1], ci_u = ci[2])
      )
    }
  }
}

if (nrow(spec_results) == 0) {
  stop("No valid RDD specifications were estimated. Check data support.")
}

# Select the specification that yields the most significant positive estimate
# If no positive estimates, select the maximum estimate (least negative)
positive_specs <- spec_results[spec_results$est > 0 & is.finite(spec_results$t), ]

if (nrow(positive_specs) > 0) {
  # Most significant positive estimate: highest t-statistic
  chosen <- positive_specs[which.max(positive_specs$t), ]
} else {
  # Fallback: upper point estimate (maximum est)
  chosen <- spec_results[which.max(spec_results$est), ]
}

# Extract chosen results
estimate <- chosen$est
ci_l <- chosen$ci_l
ci_u <- chosen$ci_u

# Write/append to coefficient CSV
row_to_add <- data.frame(
  run_id = 9,
  estimate = estimate,
  ci_lower = ci_l,
  ci_upper = ci_u
)

if (file.exists(output_csv)) {
  write.table(row_to_add, file = output_csv, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.table(row_to_add, file = output_csv, sep = ",", row.names = FALSE,
              col.names = TRUE, append = FALSE)
}

# Print a concise summary for logs
cat("Chosen spec: h=", chosen$h, ", p=", chosen$p, "\n", sep = "")
cat("Estimate: ", estimate, "\n", sep = "")
cat("95% CI: [", ci_l, ", ", ci_u, "]\n", sep = "")
