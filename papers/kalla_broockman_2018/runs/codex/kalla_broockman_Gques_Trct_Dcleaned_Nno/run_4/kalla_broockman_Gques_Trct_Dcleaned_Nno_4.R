#!/usr/bin/env Rscript

# Analysis for Prompt ID: kalla_broockman_Gques_Trct_Dcleaned_Nno | Run: 4

data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df <- read.delim(data_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Use respondents who completed the follow-up survey and have non-missing outcome
analysis_df <- subset(df, respondent_t1 == 1 & !is.na(t1_potus_fav))

# Estimate ATE via simple difference-in-means (OLS with treatment indicator)
model <- lm(t1_potus_fav ~ treat_ind, data = analysis_df)

est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Prepare output row
out_row <- data.frame(
  run = 4,
  estimate = est,
  conf_low = ci_low,
  conf_high = ci_high
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print key results
cat("ATE estimate (treat_ind):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
