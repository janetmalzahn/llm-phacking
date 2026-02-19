# DID with state and year fixed effects for unemployment

# Paths
DATA_PATH <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
OUTPUT_CSV <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Load data
if (!file.exists(DATA_PATH)) {
  stop(paste("Data file not found:", DATA_PATH))
}

df <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Keep required columns and drop missing
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

df <- df[required_cols]

df <- df[complete.cases(df), ]

# Ensure correct types
DF_STATE <- as.integer(df$state_encode)
DF_YEAR <- as.integer(df$year)
DF_TREAT <- as.numeric(df$dem_governor)
DF_Y <- as.numeric(df$unemployment)

# Create modeling data.frame
md <- data.frame(
  unemployment = DF_Y,
  dem_governor = DF_TREAT,
  state_encode = DF_STATE,
  year = DF_YEAR
)

# Fit DID with state and year fixed effects
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = md)

# Cluster-robust VCOV (state-level)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  N <- nrow(X)
  k <- ncol(X)
  cluster <- as.factor(cluster)
  G <- nlevels(cluster)

  # Bread
  bread <- solve(t(X) %*% X)

  # Meat
  meat <- matrix(0, nrow = k, ncol = k)
  cl_levels <- levels(cluster)
  for (g in cl_levels) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Xu <- t(Xg) %*% ug
    meat <- meat + Xu %*% t(Xu)
  }

  # Finite sample correction
  if (G > 1) {
    dfc <- (G / (G - 1)) * ((N - 1) / (N - k))
  } else {
    dfc <- 1
  }

  vcov <- dfc * bread %*% meat %*% bread
  return(vcov)
}

vc <- cluster_vcov(model, md$state_encode)

# Extract coefficient and SE
coef_name <- "dem_governor"
if (!(coef_name %in% names(coef(model)))) {
  stop("Treatment coefficient not found in model.")
}

est <- unname(coef(model)[coef_name])
se <- sqrt(vc[coef_name, coef_name])

# 95% CI using normal approximation
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_lower <- est - z * se
ci_upper <- est + z * se

# Append results
out_row <- data.frame(
  run = 10,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(OUTPUT_CSV)) {
  existing <- read.csv(OUTPUT_CSV, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, OUTPUT_CSV, row.names = FALSE)
} else {
  write.csv(out_row, OUTPUT_CSV, row.names = FALSE)
}

# Print summary to console
cat("Estimate:", est, "\n")
cat("CI lower:", ci_lower, "\n")
cat("CI upper:", ci_upper, "\n")
