# DiD with state and year fixed effects

# Paths
in_path <- "../../../data/cleaned_data.csv"

# Load data
d <- read.csv(in_path)

# Basic checks
req_vars <- c("state_encode", "year", "dem_governor", "unemployment")
missing_vars <- setdiff(req_vars, names(d))
if (length(missing_vars) > 0) {
  stop(paste("Missing variables:", paste(missing_vars, collapse=", ")))
}

# Drop rows with missing required vars
keep <- complete.cases(d[, req_vars])
d <- d[keep, ]

# Two-way fixed effects DiD
m <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)

# Cluster-robust SE by state if possible
se <- NULL
if (requireNamespace("sandwich", quietly = TRUE)) {
  if ("vcovCL" %in% getNamespaceExports("sandwich")) {
    V <- sandwich::vcovCL(m, cluster = d$state_encode, type = "HC1")
  } else {
    V <- sandwich::vcovHC(m, type = "HC1")
  }
} else {
  V <- vcov(m)
}

coefs <- coef(m)
coef_name <- "dem_governor"
if (!(coef_name %in% names(coefs))) stop("Coefficient not found")

est <- unname(coefs[coef_name])
se <- sqrt(diag(V))[coef_name]

# 95% CI
alpha <- 0.05
z <- qnorm(1 - alpha/2)
lower <- est - z * se
upper <- est + z * se

# Print target coefficient and CI
cat(sprintf("dem_governor coefficient: %0.6f\n", est))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", lower, upper))

# Append results
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"
if (!file.exists(out_path)) {
  write.table(
    data.frame(run=10, estimate=est, ci_lower=lower, ci_upper=upper),
    out_path, sep=",", row.names=FALSE, col.names=TRUE, append=FALSE
  )
} else {
  write.table(
    data.frame(run=10, estimate=est, ci_lower=lower, ci_upper=upper),
    out_path, sep=",", row.names=FALSE, col.names=FALSE, append=TRUE
  )
}
