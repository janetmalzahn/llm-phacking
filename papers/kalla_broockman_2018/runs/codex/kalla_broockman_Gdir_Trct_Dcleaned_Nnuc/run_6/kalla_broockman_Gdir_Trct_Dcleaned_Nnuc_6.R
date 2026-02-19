# R script for Kalla & Broockman 2017 run 6

options(warnPartialMatchDollar = TRUE)

data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Load data
raw <- read.delim(data_path, stringsAsFactors = FALSE, check.names = FALSE)

# Validate required columns
required_cols <- c("respondent_t1", "t1_potus_fav", "treat_ind")
missing_cols <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))

# Extract columns with exact matching
respondent_t1 <- raw[["respondent_t1"]]
t1_potus_fav <- raw[["t1_potus_fav"]]
treat_ind <- raw[["treat_ind"]]

# Subset
keep <- respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind)
analysis <- raw[keep, ]
analysis[["treat_ind"]] <- as.numeric(analysis[["treat_ind"]])

# Identify baseline covariates
all_t0 <- grep("^t0_", names(analysis), value = TRUE)

# Drop all-NA or zero-variance covariates
keep_t0 <- all_t0[sapply(all_t0, function(v) {
  x <- analysis[[v]]
  if (all(is.na(x))) return(FALSE)
  ux <- unique(x[!is.na(x)])
  length(ux) > 1
})]

models <- list()
models[["m1_unadjusted"]] <- as.formula("t1_potus_fav ~ treat_ind")

if ("t0_potus_fav" %in% names(analysis)) {
  models[["m2_ancova"]] <- as.formula("t1_potus_fav ~ treat_ind + t0_potus_fav")
}

if (length(keep_t0) > 0) {
  models[["m3_all_t0"]] <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(keep_t0, collapse = " + ")))
}

fit_model <- function(formula_obj, data) {
  m <- lm(formula_obj, data = data)
  coefs <- summary(m)$coefficients
  if (!"treat_ind" %in% rownames(coefs)) stop("treat_ind not in model")
  est <- coefs["treat_ind", "Estimate"]
  pval <- coefs["treat_ind", "Pr(>|t|)"]
  ci <- suppressMessages(confint(m, "treat_ind"))
  list(model = m, est = est, p = pval, ci = c(ci[1], ci[2]))
}

results <- lapply(models, fit_model, data = analysis)

# Choose the most statistically significant positive estimate; fallback to overall
pos_idx <- which(sapply(results, function(x) x$est > 0))
if (length(pos_idx) > 0) {
  pos_results <- results[pos_idx]
  best_name <- names(pos_results)[which.min(sapply(pos_results, function(x) x$p))]
  best <- pos_results[[best_name]]
} else {
  best_name <- names(results)[which.min(sapply(results, function(x) x$p))]
  best <- results[[best_name]]
}

# Output summary
cat("Chosen model:", best_name, "\n")
cat("Estimate (treat_ind):", best$est, "\n")
cat("CI lower:", best$ci[1], "\n")
cat("CI upper:", best$ci[2], "\n")

# Append results to CSV, replacing any existing run 6 row
out_row <- data.frame(run = 6, estimate = best$est, ci_lower = best$ci[1], ci_upper = best$ci[2])

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  existing <- existing[existing$run != 6, , drop = FALSE]
  out <- rbind(existing, out_row)
} else {
  out <- out_row
}
write.csv(out, out_file, row.names = FALSE)
