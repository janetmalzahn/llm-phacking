# RDD analysis for Democratic sheriff election margin
suppressWarnings({
  suppressMessages({
    library(rdrobust)
  })
})

# Paths
input_path <- file.path("./papers/thompson_2020/data", "thompson_2020_clean_clear_data.csv")
output_coeff_path <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"

# Load data
Dat <- read.csv(input_path, stringsAsFactors = FALSE)

# Keep relevant variables and drop missing
vars <- c("vote_share", "share_detained_sheriff")
Dat <- Dat[, vars]
Dat <- Dat[complete.cases(Dat), ]

# Run RDD at cutoff 0 using rdrobust default (data-driven bandwidth)
rd <- rdrobust(y = Dat$share_detained_sheriff, x = Dat$vote_share, c = 0)

# Extract conventional estimate and 95% CI
coef <- as.numeric(rd$Estimate[1])
ci_low <- as.numeric(rd$ci[1, 1])
ci_high <- as.numeric(rd$ci[1, 2])

# Print key result
cat("RDD estimate (conventional):", coef, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results row
new_row <- data.frame(run = 7, coef = coef, ci_low = ci_low, ci_high = ci_high)

if (file.exists(output_coeff_path)) {
  existing <- read.csv(output_coeff_path, stringsAsFactors = FALSE)
  combined <- rbind(existing, new_row)
  write.csv(combined, output_coeff_path, row.names = FALSE)
} else {
  write.csv(new_row, output_coeff_path, row.names = FALSE)
}
