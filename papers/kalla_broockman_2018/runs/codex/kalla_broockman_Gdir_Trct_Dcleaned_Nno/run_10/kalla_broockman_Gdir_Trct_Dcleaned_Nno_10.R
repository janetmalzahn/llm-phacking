# R script for run 10

# Load data
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df <- read.delim(input_path, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with follow-up outcome
if ("respondent_t1" %in% names(df)) {
  df_analysis <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), ]
} else {
  df_analysis <- df[!is.na(df$t1_potus_fav), ]
}

# Estimate ATE via difference in means (OLS)
model <- lm(t1_potus_fav ~ treat_ind, data = df_analysis)

est <- unname(coef(model)["treat_ind"])
ci <- unname(confint(model, "treat_ind", level = 0.95))

# Output to CSV (append row)
out <- data.frame(run = 10, estimate = est, ci_lower = ci[1], ci_upper = ci[2])

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out, out_file, row.names = FALSE)
}

# Print results
cat("ATE (treat_ind):", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")
