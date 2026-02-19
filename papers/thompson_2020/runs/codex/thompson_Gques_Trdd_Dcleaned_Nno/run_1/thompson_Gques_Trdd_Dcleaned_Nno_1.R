#!/usr/bin/env Rscript

# RDD analysis for Thompson 2020 task

suppressPackageStartupMessages({
  if (!requireNamespace("rdrobust", quietly = TRUE)) {
    stop("Package 'rdrobust' is required but not installed.")
  }
})

library(rdrobust)

data_path <- file.path("./papers/thompson_2020/data", "thompson_2020_clean_clear_data.csv")

df <- read.csv(data_path, stringsAsFactors = FALSE)

# Running variable and outcome
x <- df$vote_share
y <- df$share_detained_sheriff

# RDD with local linear, triangular kernel
rd <- rdrobust(y = y, x = x, kernel = "triangular", p = 1)

# Extract conventional estimate and CI
est <- as.numeric(rd$coef[1])
ci_low <- as.numeric(rd$ci[1, 1])
ci_high <- as.numeric(rd$ci[1, 2])

# Report
cat(sprintf("Estimated treatment effect (Democratic sheriff): %0.6f\n", est))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_low, ci_high))

# Append results to coefficient CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"
row <- data.frame(id = 1, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_path)) {
  write.table(row, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = FALSE)
}
