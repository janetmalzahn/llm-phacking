# RDD analysis for Democratic sheriff effect on detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nno | Run: 4

suppressWarnings({
  suppressMessages({
    library(rdrobust)
  })
})

# Paths
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
output_coeff_path <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

# Load data
df <- read.csv(input_path)

# Variables
x <- df$vote_share
y <- df$share_detained_sheriff

# RDD estimation at cutoff 0 with local linear (rdrobust default)
rd <- rdrobust(y, x, c = 0)

# Use bias-corrected estimate with robust CI (standard rdrobust reporting)
coef_est <- as.numeric(rd$Estimate[1, "tau.bc"])
ci_lower <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(rd$ci["Robust", "CI Upper"])

# Report to console
cat(sprintf("RDD estimate (tau.bc): %.6f\n", coef_est))
cat(sprintf("Robust CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results
if (!file.exists(output_coeff_path)) {
  write.table(
    data.frame(run = integer(), coef = numeric(), ci_lower = numeric(), ci_upper = numeric()),
    file = output_coeff_path,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
}

write.table(
  data.frame(run = 4, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper),
  file = output_coeff_path,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
