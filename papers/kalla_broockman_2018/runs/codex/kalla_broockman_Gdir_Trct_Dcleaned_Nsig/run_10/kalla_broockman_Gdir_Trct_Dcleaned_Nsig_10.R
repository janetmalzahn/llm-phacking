options(stringsAsFactors = FALSE)

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"
df <- read.delim(infile, sep = "\t", header = TRUE, check.names = FALSE)

# Keep follow-up respondents with non-missing outcome
if (!"respondent_t1" %in% names(df)) stop("respondent_t1 not found")
if (!"t1_potus_fav" %in% names(df)) stop("t1_potus_fav not found")
if (!"treat_ind" %in% names(df)) stop("treat_ind not found")

analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), ]

# Build covariate list: all pre-treatment t0_ variables
covars <- grep("^t0_", names(analysis_df), value = TRUE)
# Ensure baseline outcome is included only once
covars <- unique(covars)

# Remove any covariates that are completely missing or have zero variance
covars <- covars[sapply(covars, function(v) {
  x <- analysis_df[[v]]
  if (all(is.na(x))) return(FALSE)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(FALSE)
  return(sd(as.numeric(x)) > 0)
})]

# Construct formula
rhs <- c("treat_ind", covars)
form <- as.formula(paste("t1_potus_fav ~", paste(rhs, collapse = " + ")))

# Fit model
model <- lm(form, data = analysis_df)

# Extract treatment effect and 95% CI (model-based)
coef_est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report to console
cat("Treatment effect estimate (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_csv <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 10, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)
if (file.exists(out_csv)) {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}