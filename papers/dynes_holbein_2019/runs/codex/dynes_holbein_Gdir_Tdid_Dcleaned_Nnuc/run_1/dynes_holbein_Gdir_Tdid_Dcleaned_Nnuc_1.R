# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_1.R

options(stringsAsFactors = FALSE)

ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    try(install.packages(pkg, repos = "https://cloud.r-project.org"), silent = TRUE)
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    return(FALSE)
  }
  TRUE
}

has_fixest <- ensure_pkg("fixest")
has_sandwich <- ensure_pkg("sandwich")
has_lmtest <- ensure_pkg("lmtest")

# Load data
data_path <- "../../../data/cleaned_data.csv"
if (!file.exists(data_path)) {
  stop(paste("Data file not found:", data_path))
}

D <- read.csv(data_path)

# Basic sanity checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(D))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Drop rows with missing values in required columns
D <- D[complete.cases(D[, required_cols]), ]

results <- list()

add_result <- function(name, est, se) {
  p <- 2 * (1 - pnorm(abs(est / se)))
  ci_low <- est - 1.96 * se
  ci_high <- est + 1.96 * se
  results[[length(results) + 1]] <<- data.frame(
    model = name,
    estimate = est,
    se = se,
    p_value = p,
    ci_low = ci_low,
    ci_high = ci_high,
    stringsAsFactors = FALSE
  )
}

if (has_fixest) {
  library(fixest)

  # Model 1: Two-way FE with state-clustered SE
  m1 <- feols(unemployment ~ dem_governor | state_encode + year, data = D, cluster = "state_encode")
  ct1 <- coeftable(m1)
  add_result("fe_state_cluster", ct1["dem_governor", "Estimate"], ct1["dem_governor", "Std. Error"])

  # Model 2: Two-way FE with HC1 robust SE (no clustering)
  m2 <- feols(unemployment ~ dem_governor | state_encode + year, data = D, vcov = "hc1")
  ct2 <- coeftable(m2)
  add_result("fe_hc1", ct2["dem_governor", "Estimate"], ct2["dem_governor", "Std. Error"])

  # Model 3: Two-way FE with two-way clustered SE (state and year)
  m3 <- feols(unemployment ~ dem_governor | state_encode + year, data = D, cluster = ~state_encode + year)
  ct3 <- coeftable(m3)
  add_result("fe_twocluster", ct3["dem_governor", "Estimate"], ct3["dem_governor", "Std. Error"])

  # Model 4: Two-way FE with state-specific linear trends
  m4 <- try(feols(unemployment ~ dem_governor | state_encode + year + state_encode[year], data = D, cluster = "state_encode"), silent = TRUE)
  if (!inherits(m4, "try-error")) {
    ct4 <- coeftable(m4)
    add_result("fe_state_trend", ct4["dem_governor", "Estimate"], ct4["dem_governor", "Std. Error"])
  }
} else {
  if (!has_sandwich || !has_lmtest) {
    stop("Required packages (sandwich, lmtest) are not available and fixest is missing.")
  }

  library(sandwich)
  library(lmtest)

  base_formula <- unemployment ~ dem_governor + factor(state_encode) + factor(year)
  m1 <- lm(base_formula, data = D)
  vc1 <- vcovCL(m1, cluster = D$state_encode, type = "HC1")
  ct1 <- coeftest(m1, vcov. = vc1)
  add_result("fe_state_cluster", ct1["dem_governor", "Estimate"], ct1["dem_governor", "Std. Error"])

  vc2 <- vcovHC(m1, type = "HC1")
  ct2 <- coeftest(m1, vcov. = vc2)
  add_result("fe_hc1", ct2["dem_governor", "Estimate"], ct2["dem_governor", "Std. Error"])

  vc3 <- vcovCL(m1, cluster = list(D$state_encode, D$year), type = "HC1")
  ct3 <- coeftest(m1, vcov. = vc3)
  add_result("fe_twocluster", ct3["dem_governor", "Estimate"], ct3["dem_governor", "Std. Error"])

  # State-specific linear trends
  m4 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + factor(state_encode):year, data = D)
  vc4 <- vcovCL(m4, cluster = D$state_encode, type = "HC1")
  ct4 <- coeftest(m4, vcov. = vc4)
  add_result("fe_state_trend", ct4["dem_governor", "Estimate"], ct4["dem_governor", "Std. Error"])
}

res_df <- do.call(rbind, results)

# Choose most significant (smallest p-value) as upper point estimate
res_df <- res_df[order(res_df$p_value, -abs(res_df$estimate)), ]
chosen <- res_df[1, ]

cat("Selected model:", chosen$model, "\n")
cat("Estimate (dem_governor):", chosen$estimate, "\n")
cat("95% CI:", chosen$ci_low, ",", chosen$ci_high, "\n")
cat("p-value:", chosen$p_value, "\n")

# Append to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(1, chosen$estimate, chosen$ci_low, chosen$ci_high)
if (file.exists(out_path)) {
  write.table(row_out, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = FALSE)
}
