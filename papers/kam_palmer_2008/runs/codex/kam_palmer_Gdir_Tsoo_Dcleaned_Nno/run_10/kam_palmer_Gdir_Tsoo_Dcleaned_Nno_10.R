# Selection on observables analysis for Kam & Palmer (2008)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
ps <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates (all 1965 variables from youth and parent surveys)
all_names <- names(ps)
covariates <- c(grep("^y1965_", all_names, value = TRUE),
                grep("^p1965_", all_names, value = TRUE))

# Build formula
form <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))

# Keep complete cases on variables used
vars_used <- c("yppnscal", "college", covariates)
ps_cc <- ps[complete.cases(ps[, vars_used]), vars_used]

# Convert likely categorical variables to factor if they are integer with few unique values
# This is a conservative heuristic to avoid treating categorical codes as continuous.
make_factor_if_categorical <- function(x) {
  if (is.numeric(x)) {
    ux <- unique(x)
    ux <- ux[!is.na(ux)]
    if (length(ux) <= 10) {
      return(as.factor(x))
    }
  }
  return(x)
}

for (v in covariates) {
  if (v %in% names(ps_cc)) {
    ps_cc[[v]] <- make_factor_if_categorical(ps_cc[[v]])
  }
}

# Ensure outcome and treatment are numeric
ps_cc$yppnscal <- as.numeric(ps_cc$yppnscal)
ps_cc$college <- as.numeric(ps_cc$college)

# Fit OLS with controls
model <- lm(form, data = ps_cc)

# Extract coefficient and 95% CI for college
coef_est <- coef(model)["college"]
ci <- confint(model, "college", level = 0.95)

# Save coefficient row
out_row <- data.frame(run = 10, estimate = as.numeric(coef_est),
                      conf_low = as.numeric(ci[1]), conf_high = as.numeric(ci[2]))

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print summary to console
print(summary(model))
print(out_row)
