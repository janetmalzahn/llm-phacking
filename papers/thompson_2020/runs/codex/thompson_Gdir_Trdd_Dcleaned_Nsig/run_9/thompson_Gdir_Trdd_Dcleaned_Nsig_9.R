options(stringsAsFactors = FALSE)

primary_path <- "./papers/thompson_2020/data/thompson_2020_data.csv"
fallback_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

if (file.exists(primary_path)) {
  data_path <- primary_path
} else if (file.exists(fallback_path)) {
  data_path <- fallback_path
} else {
  stop("No data file found at expected paths.")
}

raw <- read.csv(data_path)

required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

df <- raw[, required_cols]

df <- df[is.finite(df$vote_share) & is.finite(df$share_detained_sheriff), ]

if (nrow(df) < 10) {
  stop("Not enough observations after filtering.")
}

suppressPackageStartupMessages(library(rdrobust))

res <- rdrobust(y = df$share_detained_sheriff,
                x = df$vote_share,
                c = 0,
                p = 1,
                kernel = "triangular")

est <- res[["Estimate"]][1, "tau.bc"]
ci <- res[["ci"]]["Robust", ]
ci_low <- as.numeric(ci[1])
ci_high <- as.numeric(ci[2])

cat("RDD estimate (bias-corrected):", est, "\n")
cat("Robust 95% CI:", ci_low, ci_high, "\n")

out_file <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run_id = 9, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
