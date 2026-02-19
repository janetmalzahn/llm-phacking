# Selection-on-observables analysis for college attendance and political participation

# Load data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Basic checks
if (!all(c("college", "yppnscal") %in% names(df))) {
  stop("Required variables college and yppnscal not found in data.")
}

# Covariates: all 1965 youth/parent variables
covariates <- c(grep("^y1965_", names(df), value = TRUE),
                grep("^p1965_", names(df), value = TRUE))

# Keep only needed columns
use_vars <- unique(c("yppnscal", "college", covariates))

# Subset
sub <- df[, use_vars]

# Coerce low-cardinality integer variables to factors
for (v in covariates) {
  if (v %in% names(sub)) {
    x <- sub[[v]]
    if (is.character(x)) {
      sub[[v]] <- factor(x)
    } else if (is.numeric(x)) {
      ux <- unique(x[!is.na(x)])
      if (length(ux) > 1 && length(ux) <= 8 && all(abs(ux - round(ux)) < 1e-8)) {
        sub[[v]] <- factor(x)
      }
    }
  }
}

# Ensure treatment is numeric/binary
if (is.character(sub$college)) sub$college <- factor(sub$college)

# Drop rows with missing outcome/treatment/covariates
cc <- complete.cases(sub)
sub_cc <- sub[cc, ]

# Build formula
rhs <- paste(c("college", covariates), collapse = " + ")
form <- as.formula(paste("yppnscal ~", rhs))

# Estimate
model <- lm(form, data = sub_cc)

# Extract coefficient and 95% CI for college
coef_est <- coef(model)["college"]
ci <- confint(model, "college", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Output to console
cat("Estimated ATE (college):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_row <- data.frame(run = 4, estimate = coef_est, ci_lower = ci_low, ci_upper = ci_high)
output_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

if (file.exists(output_file)) {
  write.table(out_row, file = output_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, file = output_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

