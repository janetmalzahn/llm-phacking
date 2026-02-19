# ATE of persuasive canvassing on post-treatment candidate preferences

options(stringsAsFactors = FALSE)

# Input data (relative path from run_9)
data_path <- "../../../data/NC_Canvass_2016.tab"

d <- read.delim(data_path, sep = "\t", header = TRUE)

# Use respondents with observed post-treatment outcome
use_idx <- d$respondent_t1 == 1 & !is.na(d$t1_potus_fav) & !is.na(d$treat_ind)
d_use <- d[use_idx, ]

# Difference-in-means via OLS
model <- lm(t1_potus_fav ~ treat_ind, data = d_use)

est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)

out <- data.frame(
  run = 9,
  estimate = est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (!file.exists(out_file)) {
  write.table(out, out_file, sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.table(out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
