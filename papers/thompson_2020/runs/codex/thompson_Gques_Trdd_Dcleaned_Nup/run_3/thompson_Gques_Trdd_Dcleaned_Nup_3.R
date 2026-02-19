# RDD analysis for Thompson 2020 - Run 3

suppressPackageStartupMessages({
  library(rdrobust)
})

# Data path (read-only)
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

d <- read.csv(data_path)

# Ensure required columns
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Prepare vectors and drop missing values
x <- as.numeric(d[["vote_share"]])
y <- as.numeric(d[["share_detained_sheriff"]])
cl <- as.numeric(d[["election_id"]])
idx <- complete.cases(x, y, cl)

x <- x[idx]
y <- y[idx]
cl <- cl[idx]

# Run sharp RD with local linear and clustered SEs by election_id
rd <- rdrobust(
  y = y,
  x = x,
  c = 0,
  p = 1,
  cluster = cl
)

# Extract bias-corrected estimate and 95% CI from rdrobust output
coef_bc <- as.numeric(rd$Estimate[1, "tau.bc"])
ci_lower <- as.numeric(rd$ci["Bias-Corrected", "CI Lower"])
ci_upper <- as.numeric(rd$ci["Bias-Corrected", "CI Upper"])

# Output to CSV (append)
output_path <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"

new_row <- data.frame(
  run = 3,
  estimate = coef_bc,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (!file.exists(output_path)) {
  write.table(new_row, output_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(new_row, output_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print a concise summary for logging
cat("RDD estimate (bias-corrected):", coef_bc, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
