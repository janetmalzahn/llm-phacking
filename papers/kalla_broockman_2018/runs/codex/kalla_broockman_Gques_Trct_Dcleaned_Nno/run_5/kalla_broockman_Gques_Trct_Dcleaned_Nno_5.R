# kalla_broockman_Gques_Trct_Dcleaned_Nno_5.R

data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df <- read.delim(data_path, stringsAsFactors = FALSE)

# Keep respondents with post-treatment outcome
analysis_df <- subset(df, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

model <- lm(t1_potus_fav ~ treat_ind, data = analysis_df)

est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

out <- data.frame(
  run = 5,
  estimate = est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  write.table(out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(out, out_file, row.names = FALSE)
}

print(out)
