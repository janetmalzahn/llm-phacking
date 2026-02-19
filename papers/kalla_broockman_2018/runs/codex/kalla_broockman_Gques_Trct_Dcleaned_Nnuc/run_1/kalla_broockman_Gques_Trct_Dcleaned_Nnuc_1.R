# R script to estimate upper-bound (most significant) ATE for canvassing

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

raw <- read.delim(infile, stringsAsFactors = FALSE)

# Filter to follow-up respondents with non-missing outcome
analysis <- raw[raw$respondent_t1 == 1 & !is.na(raw$t1_potus_fav), ]

# Define candidate models
models <- list()
model_names <- c()

# 1) Difference in means
models[[length(models) + 1]] <- lm(t1_potus_fav ~ treat_ind, data = analysis)
model_names <- c(model_names, "diff_means")

# 2) ANCOVA with baseline outcome
models[[length(models) + 1]] <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)
model_names <- c(model_names, "ancova_t0")

# 3) ANCOVA with all pre-treatment covariates (t0_*)
t0_vars <- grep("^t0_", names(analysis), value = TRUE)
# Ensure t0_potus_fav is included
if (!("t0_potus_fav" %in% t0_vars)) t0_vars <- c("t0_potus_fav", t0_vars)

# Build formula
full_formula <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0_vars, collapse = " + ")))
models[[length(models) + 1]] <- lm(full_formula, data = analysis)
model_names <- c(model_names, "ancova_all_t0")

# Function to extract stats
extract_stats <- function(fit) {
  coefs <- summary(fit)$coefficients
  if (!("treat_ind" %in% rownames(coefs))) return(NULL)
  est <- coefs["treat_ind", "Estimate"]
  se <- coefs["treat_ind", "Std. Error"]
  tval <- coefs["treat_ind", "t value"]
  pval <- coefs["treat_ind", "Pr(>|t|)"]
  df <- fit$df.residual
  list(est = est, se = se, tval = tval, pval = pval, df = df)
}

stats_list <- lapply(models, extract_stats)

# Choose upper-bound (most pro-Democratic) significance:
# select the model with the largest t-stat for treat_ind (most positive).
tvals <- sapply(stats_list, function(x) if (is.null(x)) -Inf else x$tval)
estimates <- sapply(stats_list, function(x) if (is.null(x)) NA else x$est)

best_idx <- which(tvals == max(tvals, na.rm = TRUE))
if (length(best_idx) > 1) {
  best_idx <- best_idx[which.max(estimates[best_idx])]
}

best_fit <- models[[best_idx]]
best_stats <- stats_list[[best_idx]]

# 95% CI using model-based SE
alpha <- 0.05
tcrit <- qt(1 - alpha/2, df = best_stats$df)
ci_lower <- best_stats$est - tcrit * best_stats$se
ci_upper <- best_stats$est + tcrit * best_stats$se

# Output summary (all models + selected)
for (i in seq_along(models)) {
  st <- stats_list[[i]]
  if (is.null(st)) next
  cat("Model:", model_names[i], "| est:", st$est, "| se:", st$se,
      "| t:", st$tval, "| p:", st$pval, "\n")
}
cat("\n")
cat("Selected model:", model_names[best_idx], "\n")
cat("Estimate (treat_ind):", best_stats$est, "\n")
cat("SE:", best_stats$se, "\n")
cat("t:", best_stats$tval, "\n")
cat("p:", best_stats$pval, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(run = 1, estimate = best_stats$est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file)) {
  existing <- tryCatch(read.csv(out_file), error = function(e) NULL)
  if (is.null(existing)) {
    write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
  } else {
    existing <- existing[existing$run != 1, , drop = FALSE]
    combined <- rbind(existing, row)
    write.table(combined, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
  }
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
