# RDD analysis for sheriff election and detainer compliance

# Locate data
path_primary <- file.path("..", "..", "..", "..", "data", "thompson_2020_data.csv")
path_fallback <- file.path("..", "..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
if (file.exists(path_primary)) {
  data_path <- path_primary
} else if (file.exists(path_fallback)) {
  data_path <- path_fallback
} else {
  stop("Data file not found in expected locations.")
}

df <- read.csv(data_path)

# Variables
y <- df$share_detained_sheriff
x <- df$vote_share

# Drop missing
keep <- !is.na(y) & !is.na(x)
df <- df[keep, ]
y <- y[keep]
x <- x[keep]

# Treatment indicator
D <- ifelse(x >= 0, 1, 0)

# Analysis frame
df2 <- data.frame(y = y, x = x, D = D)

# Bandwidth: median absolute running variable (data-driven, local)
bw <- as.numeric(stats::quantile(abs(x), 0.5, na.rm = TRUE))
if (!is.finite(bw) || bw <= 0) {
  bw <- max(abs(x), na.rm = TRUE)
}

# Triangular weights within bandwidth
w <- pmax(0, 1 - abs(x) / bw)
sub <- abs(x) <= bw

# Local linear regression with interaction
fit <- stats::lm(y ~ D + x + D:x, data = df2[sub, ], weights = w[sub])

est <- unname(stats::coef(fit)["D"])
se <- summary(fit)$coefficients["D", "Std. Error"]
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Print result
cat("Estimated effect (RDD local linear):", est, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append to output CSV
out <- data.frame(run = 2, estimate = est, ci_low = ci_low, ci_high = ci_high)
write.table(out,
            file = "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv",
            sep = ",",
            row.names = FALSE,
            col.names = FALSE,
            append = TRUE)
