# Estimate upper-bound treatment effect for run 8

# Load data
file_path <- "../../../data/NC_Canvass_2016.tab"

d <- read.delim(file_path, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with follow-up outcome
if ("respondent_t1" %in% names(d)) {
  d <- d[d$respondent_t1 == 1, ]
}

d <- d[!is.na(d$t1_potus_fav), ]

# Build model formulas
formula_1 <- t1_potus_fav ~ treat_ind
formula_2 <- t1_potus_fav ~ treat_ind + t0_potus_fav

covars <- grep("^t0_", names(d), value = TRUE)
covars <- unique(c("t0_potus_fav", covars))

formula_3 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(covars, collapse = " + ")))

models <- list(
  diff_means = lm(formula_1, data = d),
  ancova = lm(formula_2, data = d),
  covariate_adjusted = lm(formula_3, data = d)
)

# Extract treatment effect and choose upper-bound estimate (largest point estimate).
results <- data.frame(
  model = character(),
  estimate = numeric(),
  se = numeric(),
  t = numeric(),
  df = numeric(),
  stringsAsFactors = FALSE
)

for (mname in names(models)) {
  m <- models[[mname]]
  s <- summary(m)
  if (!"treat_ind" %in% rownames(s$coefficients)) next
  est <- s$coefficients["treat_ind", "Estimate"]
  se <- s$coefficients["treat_ind", "Std. Error"]
  tval <- s$coefficients["treat_ind", "t value"]
  df <- s$df[2]
  results <- rbind(results, data.frame(model = mname, estimate = est, se = se, t = tval, df = df))
}

if (nrow(results) == 0) stop("No treatment coefficient found.")

# Upper point estimate: choose the largest estimate; break ties by t-statistic
best_idx <- which.max(results$estimate + results$t * 1e-9)
best <- results[best_idx, ]

alpha <- 0.05
tcrit <- qt(1 - alpha/2, df = best$df)
ci_low <- best$estimate - tcrit * best$se
ci_high <- best$estimate + tcrit * best$se

# Output coefficient and CI
cat("Selected model:", best$model, "\n")
cat("Estimate:", best$estimate, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(run = 8, estimate = best$estimate, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  if ("run" %in% names(existing)) {
    existing <- existing[existing$run != 8, ]
  }
  out <- rbind(existing, new_row)
  write.csv(out, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}

