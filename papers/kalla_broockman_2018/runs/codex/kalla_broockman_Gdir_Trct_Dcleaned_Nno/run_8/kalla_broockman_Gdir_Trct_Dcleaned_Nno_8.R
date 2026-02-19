# Load data
DATA_PATH <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")

df <- read.delim(DATA_PATH, stringsAsFactors = FALSE, header = TRUE, sep = "\t")

# Keep respondents with observed outcome
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), ]

# Simple difference-in-means via OLS
model <- lm(t1_potus_fav ~ treat_ind, data = analysis_df)

est <- coef(model)["treat_ind"]
ci <- confint(model)["treat_ind", ]

# Output row
out <- data.frame(
  run = 8,
  estimate = as.numeric(est),
  conf_low = as.numeric(ci[1]),
  conf_high = as.numeric(ci[2])
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print estimate and CI
cat("ATE (treat_ind):", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")