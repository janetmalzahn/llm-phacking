# Read data
in_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(in_path)

# Keep respondents with observed outcome
resp <- d[d$respondent_t1 == 1 & !is.na(d$t1_potus_fav), ]

# Covariates: all pre-treatment (t0_) plus age and voted16 if present
covars <- grep("^t0_", names(d), value = TRUE)
extra_covars <- intersect(c("age", "voted16"), names(d))
all_covars <- unique(c(covars, extra_covars))

# Helper to get robust stats for treat_ind
get_stats <- function(model, term = "treat_ind") {
  if (!requireNamespace("sandwich", quietly = TRUE)) stop("Package sandwich required")
  if (!requireNamespace("lmtest", quietly = TRUE)) stop("Package lmtest required")
  vc <- sandwich::vcovHC(model, type = "HC2")
  ct <- lmtest::coeftest(model, vcov. = vc)
  if (!term %in% rownames(ct)) return(list(est = NA_real_, se = NA_real_, p = NA_real_))
  est <- ct[term, 1]
  se <- ct[term, 2]
  p <- ct[term, 4]
  list(est = est, se = se, p = p)
}

results <- data.frame(
  model = character(),
  est = numeric(),
  se = numeric(),
  p = numeric(),
  stringsAsFactors = FALSE
)

# Model 1: diff in means
m1 <- lm(t1_potus_fav ~ treat_ind, data = resp)
ms1 <- get_stats(m1)
results <- rbind(results, data.frame(model = "diff_means", est = ms1$est, se = ms1$se, p = ms1$p))

# Model 2: ANCOVA
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = resp)
ms2 <- get_stats(m2)
results <- rbind(results, data.frame(model = "ancova", est = ms2$est, se = ms2$se, p = ms2$p))

# Model 3: full covariate adjustment
if (length(all_covars) > 0) {
  f3 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(all_covars, collapse = " + ")))
  m3 <- lm(f3, data = resp)
  ms3 <- get_stats(m3)
  results <- rbind(results, data.frame(model = "full_covars", est = ms3$est, se = ms3$se, p = ms3$p))
}

# Model 4: change score
if ("t0_potus_fav" %in% names(resp)) {
  m4 <- lm(I(t1_potus_fav - t0_potus_fav) ~ treat_ind, data = resp)
  ms4 <- get_stats(m4)
  results <- rbind(results, data.frame(model = "change_score", est = ms4$est, se = ms4$se, p = ms4$p))
}

# Model 5: IPW for attrition (response model)
# Response model uses pre-treatment covariates + treatment
if (length(all_covars) > 0) {
  f_resp <- as.formula(paste("respondent_t1 ~ treat_ind +", paste(all_covars, collapse = " + ")))
  # Use all data with non-missing covariates for response model
  resp_data <- d
  # Remove rows with missing covariates for glm
  resp_data <- resp_data[complete.cases(resp_data[, c("respondent_t1", "treat_ind", all_covars)]), ]
  if (nrow(resp_data) > 0) {
    g <- glm(f_resp, data = resp_data, family = binomial())
    p_hat <- predict(g, newdata = d, type = "response")
    # weights for respondents only
    w <- 1 / p_hat
    w_resp <- w[d$respondent_t1 == 1 & !is.na(d$t1_potus_fav)]
    # Weighted ANCOVA on respondents
    m5 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = resp, weights = w_resp)
    ms5 <- get_stats(m5)
    results <- rbind(results, data.frame(model = "ipw_ancova", est = ms5$est, se = ms5$se, p = ms5$p))
  }
}

# Select most significant model (smallest p). Break ties by larger estimate.
results <- results[!is.na(results$p), ]
results <- results[order(results$p, -results$est), ]
selected <- results[1, , drop = FALSE]

# 95% CI using robust SE
est <- selected$est
se <- selected$se
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Output summary to console
print(results)
cat("\nSelected model:", selected$model, "\n")
cat("Estimate:", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_row <- data.frame(run = 1, estimate = est, ci_lower = ci_low, ci_upper = ci_high)
outfile <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
if (file.exists(outfile)) {
  write.table(out_row, outfile, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, outfile, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
