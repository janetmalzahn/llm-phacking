# RDD analysis for Democratic sheriff effect on detainer compliance

suppressWarnings({
  suppressMessages({
    library(rdrobust)
  })
})

# Paths
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
output_coef_path <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"

# Load data
D <- read.csv(input_path)

# Extract variables using [[ to avoid $ issues in this environment
Y <- D[["share_detained_sheriff"]]
X <- D[["vote_share"]]
cluster_id <- D[["election_id"]]

# Drop missing
keep <- !is.na(Y) & !is.na(X)
Y <- Y[keep]
X <- X[keep]
cluster_id <- cluster_id[keep]

# RDD: local linear, triangular kernel, MSE-optimal bandwidth, clustered at election_id
rd_out <- rdrobust(y = Y, x = X, c = 0, p = 1, kernel = "triangular", cluster = cluster_id)

est <- rd_out[["Estimate"]]
ci <- rd_out[["ci"]]

coef <- as.numeric(est[1, "tau.bc"])
ci_low <- as.numeric(ci["Robust", "CI Lower"])
ci_high <- as.numeric(ci["Robust", "CI Upper"])

# Print key results
cat("RDD estimate (bias-corrected):", coef, "\n")
cat("Robust 95% CI:", ci_low, "to", ci_high, "\n")

# Append results to CSV
new_row <- data.frame(run = 6, coef = coef, ci_low = ci_low, ci_high = ci_high)

if (file.exists(output_coef_path)) {
  write.table(new_row, output_coef_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, output_coef_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
