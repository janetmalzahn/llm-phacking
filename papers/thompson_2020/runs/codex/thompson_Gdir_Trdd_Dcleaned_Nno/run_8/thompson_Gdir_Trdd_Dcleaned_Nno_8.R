# RDD analysis for Thompson 2020 run 8

# Paths
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
output_coeff_path <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

# Load data
raw <- read.csv(input_path)

# Use [[ ]] to avoid broken $ method in this environment
x <- raw[["vote_share"]]
y <- raw[["share_detained_sheriff"]]

# Drop missing
ok <- is.finite(x) & is.finite(y)
x <- x[ok]
y <- y[ok]

# Treatment indicator (Democratic sheriff wins at vote_share >= 0)
treat <- ifelse(x >= 0, 1, 0)

# Bandwidth (rule-of-thumb for local linear)
# This is a pragmatic kernel regression bandwidth; avoids reliance on rdrobust which errors in this environment.
n <- length(x)
bw <- 1.84 * sd(x) * n^(-1/5)
if (!is.finite(bw) || bw <= 0) {
  # fallback to 10 if something goes wrong
  bw <- 10
}

# Local linear regression within bandwidth with triangular weights
in_bw <- abs(x) <= bw
x_bw <- x[in_bw]
y_bw <- y[in_bw]
treat_bw <- treat[in_bw]
weights_bw <- 1 - abs(x_bw) / bw

# Fit model
model <- lm(y_bw ~ treat_bw + x_bw + treat_bw:x_bw, weights = weights_bw)

# Robust SE if available
coef_name <- "treat_bw"
coef_est <- unname(coef(model)[coef_name])

if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
  vc <- sandwich::vcovHC(model, type = "HC1")
  se <- sqrt(diag(vc))[coef_name]
} else {
  se <- summary(model)$coefficients[coef_name, "Std. Error"]
}

# 95% CI
ci_lower <- coef_est - 1.96 * se
ci_upper <- coef_est + 1.96 * se

# Report
cat("RDD estimate (Democratic sheriff effect)\n")
cat(sprintf("Bandwidth: %.4f\n", bw))
cat(sprintf("Estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to CSV
if (!file.exists(output_coeff_path)) {
  write.table(
    data.frame(run = integer(), coef = numeric(), ci_lower = numeric(), ci_upper = numeric()),
    file = output_coeff_path,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
}

out_row <- data.frame(run = 8, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)
write.table(out_row, file = output_coeff_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
