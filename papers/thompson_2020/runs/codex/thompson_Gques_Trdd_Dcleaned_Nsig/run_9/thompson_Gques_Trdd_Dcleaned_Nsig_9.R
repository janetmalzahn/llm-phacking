# RDD analysis for Thompson 2020 run 9

# Paths
wd <- getwd()
data_dir <- "./papers/thompson_2020/data"
primary_file <- file.path(data_dir, "thompson_2020_data.csv")
fallback_file <- file.path(data_dir, "thompson_2020_clean_clear_data.csv")

if (file.exists(primary_file)) {
  data_path <- primary_file
} else if (file.exists(fallback_file)) {
  data_path <- fallback_file
  message("Note: thompson_2020_data.csv not found; using thompson_2020_clean_clear_data.csv instead.")
} else {
  stop("No data file found in data directory.")
}

d <- read.csv(data_path)

# Required columns
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# RDD using rdrobust with clustering by election_id
suppressMessages(library(rdrobust))

x <- d$vote_share
y <- d$share_detained_sheriff
cl <- d$election_id

res <- rdrobust(y, x, c = 0, p = 1, kernel = "triangular", cluster = cl)

# Use robust bias-corrected estimate and CI
coef_hat <- as.numeric(res$coef["Robust", "Coeff"])
ci_low <- as.numeric(res$ci["Robust", "CI Lower"])
ci_high <- as.numeric(res$ci["Robust", "CI Upper"])

# Report results
cat("RDD estimate (Robust):", coef_hat, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to results CSV
out_csv <- file.path(wd, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv")
row_out <- data.frame(run = 9, coef = coef_hat, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_csv)) {
  write.table(row_out, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
