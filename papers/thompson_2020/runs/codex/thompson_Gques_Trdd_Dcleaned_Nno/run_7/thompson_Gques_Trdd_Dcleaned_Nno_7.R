# RDD analysis for Thompson 2020 data

suppressMessages(library(rdrobust))

# Resolve data path (prefer the requested filename if present)
data_path_1 <- file.path("..", "..", "..", "..", "data", "thompson_2020_data.csv")
data_path_2 <- file.path("..", "..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")

if (file.exists(data_path_1)) {
  data_path <- data_path_1
} else if (file.exists(data_path_2)) {
  data_path <- data_path_2
} else {
  stop("Could not find data file in expected locations.")
}

d <- read.csv(data_path, check.names = FALSE)

y <- d[["share_detained_sheriff"]]
x <- d[["vote_share"]]

ok <- is.finite(y) & is.finite(x)

res <- rdrobust(y[ok], x[ok], c = 0)

# Use bias-corrected point estimate with robust CI
est <- res[["Estimate"]][1, "tau.bc"]
ci <- res[["ci"]]
ci_lower <- ci["Robust", "CI Lower"]
ci_upper <- ci["Robust", "CI Upper"]

# Append results
out_path <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"
row <- data.frame(run_id = 7, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)

if (!file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

cat("Estimate (tau.bc):", est, "\n")
cat("Robust 95% CI:", ci_lower, ci_upper, "\n")
