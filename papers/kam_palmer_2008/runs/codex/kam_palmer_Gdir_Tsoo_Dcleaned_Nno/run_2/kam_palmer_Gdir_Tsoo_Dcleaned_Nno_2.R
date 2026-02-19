# Selection-on-observables estimate for college attendance and political participation
# Prompt ID: kam_palmer_Gdir_Tsoo_Dcleaned_Nno | Run: 2

data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

outcome <- "yppnscal"
treat <- "college"

# Read data
raw <- read.csv(data_path, stringsAsFactors = FALSE)

# Identify covariates (pre-treatment only)
covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Subset to relevant variables
vars <- c(outcome, treat, covars)
df <- raw[, vars]

# Ensure treatment is numeric 0/1 when possible
make_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    suppressWarnings(xn <- as.numeric(x))
    return(xn)
  }
  return(x)
}

df[[treat]] <- make_numeric(df[[treat]])

# Convert character covariates to factors; convert low-cardinality integer covariates to factors
for (v in covars) {
  x <- df[[v]]
  if (is.character(x)) {
    df[[v]] <- factor(x)
  } else if (is.numeric(x)) {
    ux <- unique(x)
    ux <- ux[!is.na(ux)]
    if (length(ux) <= 10 && all(abs(ux - round(ux)) < 1e-8)) {
      df[[v]] <- factor(x)
    }
  }
}

# Drop rows with missing values in any model variable
model_df <- df[complete.cases(df), ]

# Fit regression adjustment model
fml <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))
model <- lm(fml, data = model_df)

coef_est <- unname(coef(model)[treat])
ci <- confint(model, treat, level = 0.95)
conf_low <- unname(ci[1])
conf_high <- unname(ci[2])

cat("Estimate (college):", coef_est, "\n")
cat("95% CI:", conf_low, conf_high, "\n")

# Append results
out_row <- data.frame(
  run = 2,
  estimate = coef_est,
  conf_low = conf_low,
  conf_high = conf_high
)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (!file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
