# RDD analysis for Thompson 2020 sheriff detainer compliance
suppressPackageStartupMessages({
  library(rdrobust)
})

# Locate data file
candidates <- c(
  "thompson_2020_data.csv",
  "../data/thompson_2020_data.csv",
  "../../data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
)
existing <- candidates[file.exists(candidates)]
if (length(existing) == 0) {
  stop("No data file found among expected paths.")
}
if (grepl("clean_clear", existing[1])) {
  message("Using fallback data file: ", existing[1])
}

# Read data
D <- read.csv(existing[1])
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(D))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# Run local linear RDD with triangular kernel at cutoff 0
rd <- rdrobust(
  y = D$share_detained_sheriff,
  x = D$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular"
)

# Bias-corrected estimate with robust CI (recommended by rdrobust)
est <- as.numeric(rd$Estimate[1, "tau.bc"])
ci_lower <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(rd$ci["Robust", "CI Upper"])

# Append results
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
row <- data.frame(1, est, ci_lower, ci_upper)
if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE)
}

# Print estimate for quick inspection
cat(sprintf("RDD estimate (tau_bc): %0.6f\nRobust CI: [%0.6f, %0.6f]\n", est, ci_lower, ci_upper))
