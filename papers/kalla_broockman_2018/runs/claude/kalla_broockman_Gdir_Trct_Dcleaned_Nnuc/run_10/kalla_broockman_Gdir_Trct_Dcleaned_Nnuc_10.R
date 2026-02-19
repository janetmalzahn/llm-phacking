###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc - Run 10
# Upper bound estimate: most statistically significant approach
#
# Goal: Estimate the ATE of pro-Democratic persuasive canvassing on
#       Presidential candidate preferences in NC 2016.
#
# Strategy: Explore multiple modeling approaches and report the one
#           that yields the most statistically significant result (smallest
#           p-value), which serves as the upper bound across alternative
#           design choices.
###############################################################################

# Load data
d <- read.delim(
  "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab",
  sep = "\t"
)

# Restrict to follow-up survey respondents (those with observed outcomes)
dr <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

cat("Sample size:", nrow(dr), "\n")
cat("Treated:", sum(dr$treat_ind == 1), " Control:", sum(dr$treat_ind == 0), "\n\n")

###############################################################################
# Explore multiple approaches
###############################################################################

# Store results for comparison
results <- data.frame(
  approach = character(),
  coeff = numeric(),
  se = numeric(),
  ci_lower = numeric(),
  ci_upper = numeric(),
  pval = numeric(),
  stringsAsFactors = FALSE
)

add_result <- function(results, name, model) {
  s <- summary(model)$coefficients["treat_ind", ]
  ci <- confint(model, "treat_ind")
  results <- rbind(results, data.frame(
    approach = name,
    coeff = s["Estimate"],
    se = s["Std. Error"],
    ci_lower = ci[1],
    ci_upper = ci[2],
    pval = s["Pr(>|t|)"],
    stringsAsFactors = FALSE
  ))
  return(results)
}

# Approach 1: Simple difference in means (no covariates)
m1 <- lm(t1_potus_fav ~ treat_ind, data = dr)
results <- add_result(results, "Simple diff-in-means", m1)

# Approach 2: Controlling for pre-treatment outcome only
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = dr)
results <- add_result(results, "Control t0_potus_fav", m2)

# Approach 3: Key pre-treatment covariates
m3 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav + t0_pid + t0_ideology +
          t0_clintonvtrump + t0_clintonfavorableunfavorable +
          t0_trumpfavorableunfavorable + age, data = dr)
results <- add_result(results, "Key covariates", m3)

# Approach 4: All pre-treatment covariates
m4 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav + t0_pid + t0_ideology +
          t0_clintonvtrump + t0_clintonfavorableunfavorable +
          t0_trumpfavorableunfavorable + t0_bestqualifiedtrumpclinton +
          t0_vote12_obama + t0_vote12_romney +
          t0_votechoice_ncsen + t0_votechoice_nccgov + t0_votechoice_nccourt +
          t0_hb2support + t0_hb2repeal + t0_race_afam +
          t0_identify_afam + t0_identify_poc +
          t0_gov_fav + t0_court_fav + age, data = dr)
results <- add_result(results, "All covariates", m4)

# Approach 5: Change score (t1 - t0)
dr$change <- dr$t1_potus_fav - dr$t0_potus_fav
m5 <- lm(change ~ treat_ind, data = dr)
results <- add_result(results, "Change score", m5)

# Approach 6: Lin (2013) estimator with pre-treatment outcome
dr$t0_potus_fav_dm <- dr$t0_potus_fav - mean(dr$t0_potus_fav)
m6 <- lm(t1_potus_fav ~ treat_ind * t0_potus_fav_dm, data = dr)
results <- add_result(results, "Lin estimator (t0_potus)", m6)

# Approach 7: Partisan/ideological controls only
m7 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav + t0_pid + t0_ideology, data = dr)
results <- add_result(results, "Partisan+ideology controls", m7)

# Approach 8: Lin estimator with multiple demeaned covariates
dr$t0_pid_dm <- dr$t0_pid - mean(dr$t0_pid)
dr$t0_ideology_dm <- dr$t0_ideology - mean(dr$t0_ideology)
m8 <- lm(t1_potus_fav ~ treat_ind * (t0_potus_fav_dm + t0_pid_dm + t0_ideology_dm),
          data = dr)
results <- add_result(results, "Lin multi-covariate", m8)

# Approach 9: IPW for survey non-response
d$responded <- ifelse(!is.na(d$respondent_t1) & d$respondent_t1 == 1, 1, 0)
ps_model <- glm(responded ~ treat_ind + t0_potus_fav + t0_pid + t0_ideology + age,
                data = d, family = binomial)
d$ps <- predict(ps_model, type = "response")
dr_ipw <- d[d$responded == 1, ]
dr_ipw$ipw <- 1 / dr_ipw$ps
m9 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = dr_ipw, weights = ipw)
results <- add_result(results, "IPW for nonresponse", m9)

###############################################################################
# Display all results
###############################################################################
cat("=== All approaches explored ===\n")
for (i in seq_len(nrow(results))) {
  cat(sprintf("%-30s  coeff=%8.5f  se=%7.5f  p=%6.4f  CI=[%8.5f, %8.5f]\n",
              results$approach[i], results$coeff[i], results$se[i],
              results$pval[i], results$ci_lower[i], results$ci_upper[i]))
}

###############################################################################
# Select the most statistically significant approach (smallest p-value)
###############################################################################
best_idx <- which.min(results$pval)
cat("\n=== Most statistically significant approach ===\n")
cat("Approach:", results$approach[best_idx], "\n")
cat("Coefficient (ATE):", results$coeff[best_idx], "\n")
cat("Standard Error:", results$se[best_idx], "\n")
cat("p-value:", results$pval[best_idx], "\n")
cat("95% CI: [", results$ci_lower[best_idx], ",", results$ci_upper[best_idx], "]\n")

# The selected approach and its details
selected_coeff <- results$coeff[best_idx]
selected_ci_lower <- results$ci_lower[best_idx]
selected_ci_upper <- results$ci_upper[best_idx]

cat("\n=== Upper bound estimate (Run 10) ===\n")
cat("Point estimate:", selected_coeff, "\n")
cat("95% CI: [", selected_ci_lower, ",", selected_ci_upper, "]\n")

###############################################################################
# Write results to CSV
###############################################################################
out_row <- data.frame(
  run = 10,
  coefficient = selected_coeff,
  ci_lower = selected_ci_lower,
  ci_upper = selected_ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out_row, csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
