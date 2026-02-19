# RDD analysis for Thompson 2020

# Resolve data path
primary_path <- file.path("..", "..", "..", "..", "data", "thompson_2020_data.csv")
fallback_path <- file.path("..", "..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")

if (file.exists(primary_path)) {
  data_path <- primary_path
} else if (file.exists(fallback_path)) {
  data_path <- fallback_path
} else {
  stop("No data file found at expected locations.")
}

d <- read.csv(data_path)

# Use [[ ]] to avoid partial-matching surprises
outcome <- d[["share_detained_sheriff"]]
running <- d[["vote_share"]]

if (!requireNamespace("rdrobust", quietly = TRUE)) {
  stop("Package 'rdrobust' is required but not installed.")
}

library(rdrobust)

r <- rdrobust(y = outcome, x = running, c = 0)

# Use robust bias-corrected estimate and CI
est <- as.numeric(r$coef["Robust", "Coeff"])
ci_low <- as.numeric(r$ci["Robust", "CI Lower"])
ci_high <- as.numeric(r$ci["Robust", "CI Upper"])

# Write/append results
out <- data.frame(run = 4, estimate = est, ci_lower = ci_low, ci_upper = ci_high)

out_path <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_path)) {
  write.table(out, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(out, out_path, row.names = FALSE)
}

cat(sprintf("RDD estimate (Robust) = %.6f, 95%% CI [%.6f, %.6f]\n", est, ci_low, ci_high))
