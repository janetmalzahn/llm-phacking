# Difference-in-differences with state and year fixed effects

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data
 df <- read.csv(input_path)

# Keep required columns and drop missing values
 df <- df[, c("state_encode", "year", "dem_governor", "unemployment")]
 df <- na.omit(df)

# Ensure factors for fixed effects
 df$state_encode <- as.factor(df$state_encode)
 df$year <- as.factor(df$year)

# Two-way fixed effects model
 model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Extract coefficient and confidence interval for dem_governor
 est <- coef(model)["dem_governor"]
 ci <- confint(model, "dem_governor", level = 0.95)

# Output results
 results <- data.frame(
   run = 7,
   estimate = as.numeric(est),
   conf_low = as.numeric(ci[1]),
   conf_high = as.numeric(ci[2])
 )

output_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

if (file.exists(output_csv)) {
  write.table(results, file = output_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(results, file = output_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

print(results)
