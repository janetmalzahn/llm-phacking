# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_6.R

options(stringsAsFactors = FALSE)

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
df <- read.delim(infile)

# Analysis sample: follow-up respondents with observed outcome and treatment
analysis <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav) & !is.na(df$treat_ind), ]

# Covariates
all_t0 <- grep("^t0_", names(analysis), value = TRUE)
other_t0 <- setdiff(all_t0, "t0_potus_fav")

# Helper to compute HC2 robust SE for treatment coefficient
get_coef <- function(model, coef_name = "treat_ind") {
  if (requireNamespace("sandwich", quietly = TRUE)) {
    vc <- sandwich::vcovHC(model, type = "HC2")
    se <- sqrt(diag(vc))
  } else {
    se <- summary(model)$coefficients[, "Std. Error"]
  }

  est <- coef(model)[coef_name]
  se_t <- se[coef_name]
  t_stat <- est / se_t
  p_val <- 2 * (1 - pnorm(abs(t_stat)))
  ci_low <- est - 1.96 * se_t
  ci_high <- est + 1.96 * se_t

  data.frame(
    estimate = est,
    se = se_t,
    t_stat = t_stat,
    p_val = p_val,
    ci_low = ci_low,
    ci_high = ci_high
  )
}

# Model specifications
specs <- list()

# 1) Unadjusted
m1 <- lm(t1_potus_fav ~ treat_ind, data = analysis)
specs[["unadjusted"]] <- get_coef(m1)

# 2) ANCOVA with baseline outcome
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)
specs[["ancova"]] <- get_coef(m2)

# 3) ANCOVA + all other pre-treatment covariates
if (length(other_t0) > 0) {
  f3 <- as.formula(paste("t1_potus_fav ~ treat_ind + t0_potus_fav +", paste(other_t0, collapse = " + ")))
  m3 <- lm(f3, data = analysis)
  specs[["ancova_plus_t0"]] <- get_coef(m3)
}

# Select model for upper point estimate (largest estimate; tie-breaker: smallest p-value)
res <- do.call(rbind, specs)
res$model <- rownames(res)

max_est <- max(res$estimate, na.rm = TRUE)
subset_max <- res[res$estimate == max_est, ]
if (nrow(subset_max) > 1) {
  subset_max <- subset_max[order(subset_max$p_val), ]
}
selected <- subset_max[1, ]

# Report
cat("Selected model:", selected$model, "\n")
cat("Estimate:", selected$estimate, "\n")
cat("CI:", selected$ci_low, selected$ci_high, "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
out_row <- data.frame(
  run = 6,
  estimate = selected$estimate,
  ci_low = selected$ci_low,
  ci_high = selected$ci_high
)

if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
