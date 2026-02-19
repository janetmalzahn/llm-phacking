# RDD analysis for sheriff detention compliance

suppressPackageStartupMessages({
  library(rdrobust)
})

# Paths
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
output_coeff_path <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

# Load data
 d <- read.csv(input_path)

# Running variable and outcome
x <- d$vote_share
 y <- d$share_detained_sheriff

# RDD estimation at cutoff 0
r <- rdrobust(y, x, c = 0)

# Extract conventional estimate and CI
est <- as.numeric(r$Estimate[1, "tau.us"])
ci_lower <- as.numeric(r$ci["Conventional", "CI Lower"])
ci_upper <- as.numeric(r$ci["Conventional", "CI Upper"])

# Report in console
cat("RDD estimate (conventional):", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append row: 1, estimate, lower, upper
out_row <- data.frame(1, est, ci_lower, ci_upper)
write.table(out_row, file = output_coeff_path, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
