# DiD with state and year fixed effects

# Load data
DATA_PATH <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(DATA_PATH)

# Keep needed columns and drop missing
needed <- c("state_encode", "year", "dem_governor", "unemployment")
df <- df[needed]
df <- na.omit(df)

# Fit two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Extract coefficient and 95% CI
est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor", level = 0.95)

# Report estimate
print(est)
print(ci)

# Append results to CSV
out_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"
row <- data.frame(run = 4, estimate = as.numeric(est), conf_low = as.numeric(ci[1]), conf_high = as.numeric(ci[2]))

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, row)
} else {
  combined <- row
}

write.csv(combined, out_file, row.names = FALSE)
