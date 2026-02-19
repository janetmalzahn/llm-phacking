# kalla_broockman_Gques_Trct_Dcleaned_Nno_6.R

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
df <- read.delim(infile, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with post-treatment survey
if ("respondent_t1" %in% names(df)) {
  df <- df[df$respondent_t1 == 1, ]
}

# OLS difference in means
model <- lm(t1_potus_fav ~ treat_ind, data = df)

coef_est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Output row
out_row <- data.frame(
  run = 6,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print estimate and CI
print(out_row)
