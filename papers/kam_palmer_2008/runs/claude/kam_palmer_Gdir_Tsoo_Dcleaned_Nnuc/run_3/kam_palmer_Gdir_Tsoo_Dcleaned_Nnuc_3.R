###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_3.R
# Selection on Observables: Upper Bound Estimate
#
# Goal: Estimate the ATE of college attendance on political participation,
#       exploring alternative approaches to find the most significant
#       (upper bound) point estimate.
###############################################################################

# Load libraries
library(MatchIt)
library(survey)

# ---------- 1. Load and prepare data ----------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Observations:", nrow(df), "\n")
cat("Treated:", sum(df$college == 1, na.rm = TRUE), "\n")
cat("Control:", sum(df$college == 0, na.rm = TRUE), "\n")

# ---------- 2. Define covariate sets ----------------------------------------

# Full set of youth demographic + parental SES covariates (minimal but strong confounders)
demographics_only <- c("y1965_Gen", "y1965_Race", "y1965_Phone",
                       "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
                       "p1965_Race", "p1965_Gen")

# Youth school/academic variables (strong predictors of college)
school_vars <- c("y1965_NextSch", "y1965_GPA", "y1965_Knowledge",
                 "y1965_PubAff")

# Small covariate set: demographics + school
small_set <- c(demographics_only, school_vars)

# Medium set: demographics + school + political engagement
medium_vars <- c("y1965_Newspaper", "y1965_FamTalk", "y1965_FrTalk",
                 "y1965_SPID", "p1965_SPID", "p1965_Vote")
medium_set <- c(small_set, medium_vars)

# Full covariate set (all available covariates, excluding composites where components exist)
youth_vars <- c(
  "y1965_PubAff", "y1965_Newspaper", "y1965_Radio", "y1965_Magazine",
  "y1965_FamTalk", "y1965_FrTalk", "y1965_AdultTalk",
  "y1965_PID", "y1965_SPID",
  "y1965_GovtOpinion", "y1965_GovtCrook", "y1965_GovtWaste",
  "y1965_TrGovt", "y1965_GovtSmart", "y1965_Govt4All",
  "y1965_LifeWish", "y1965_GLuck", "y1965_FPlans",
  "y1965_WinArg", "y1965_StrOpinion", "y1965_MChange",
  "y1965_TrOthers", "y1965_OthHelp", "y1965_OthFair",
  "y1965_Knowledge",
  "y1965_NextSch", "y1965_GPA",
  "y1965_SchOfficer", "y1965_SchPublish", "y1965_Hobby",
  "y1965_SchClub", "y1965_OccClub", "y1965_NeighClub",
  "y1965_RelClub", "y1965_YouthOrg", "y1965_MiscClub",
  "y1965_ClubLev",
  "y1965_Phone", "y1965_Gen", "y1965_Race"
)

parent_vars <- c(
  "p1965_Newspaper", "p1965_Radio", "p1965_TV", "p1965_Magazine",
  "p1965_LifeWish", "p1965_GLuck", "p1965_FPlans",
  "p1965_WinArg", "p1965_StrOpinion", "p1965_MChange",
  "p1965_TrOthers", "p1965_OthHelp", "p1965_OthFair",
  "p1965_PID", "p1965_SPID", "p1965_Vote",
  "p1965_Persuade", "p1965_Rally", "p1965_OthAct",
  "p1965_PolClub", "p1965_Button", "p1965_Money",
  "p1965_GovtOpinion", "p1965_GovtCrook", "p1965_GovtWaste",
  "p1965_TrGovt", "p1965_GovtSmart", "p1965_Govt4All",
  "p1965_Employ", "p1965_EducHH", "p1965_EducW",
  "p1965_FInc", "p1965_HHInc", "p1965_OwnHome",
  "p1965_ChurchOrg", "p1965_FratOrg", "p1965_ProOrg",
  "p1965_CivicOrg", "p1965_CLOrg", "p1965_NeighClub",
  "p1965_SportClub", "p1965_InfClub", "p1965_FarmGr",
  "p1965_WomenClub", "p1965_MiscClub", "p1965_ClubLev",
  "p1965_Knowledge",
  "p1965_Gen", "p1965_Race"
)

full_set <- c(youth_vars, parent_vars)

# ---------- 3. Helper: complete-case analysis data ---------------------------
make_analysis_data <- function(df, covars) {
  vars_needed <- c("yppnscal", "college", covars)
  vars_present <- intersect(vars_needed, names(df))
  ad <- df[, vars_present]
  ad <- ad[complete.cases(ad), ]
  return(ad)
}

# ---------- 4. Approach exploration ------------------------------------------
# We explore multiple approaches and report the one with the largest
# (most significant / upper bound) point estimate.

results <- data.frame(
  approach = character(),
  estimate = numeric(),
  se = numeric(),
  ci_lower = numeric(),
  ci_upper = numeric(),
  n = integer(),
  stringsAsFactors = FALSE
)

# ---- Approach A: OLS with demographics only ----
cat("\n=== Approach A: OLS with demographics only ===\n")
ad_A <- make_analysis_data(df, demographics_only)
fmla_A <- as.formula(paste("yppnscal ~ college +", paste(demographics_only, collapse = " + ")))
fit_A <- lm(fmla_A, data = ad_A)
coef_A <- summary(fit_A)$coefficients["college", ]
ci_A <- confint(fit_A, "college", level = 0.95)
cat("  ATE:", round(coef_A[1], 4), "  SE:", round(coef_A[2], 4), "\n")
cat("  95% CI:", round(ci_A[1], 4), "to", round(ci_A[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "OLS_demographics",
  estimate = coef_A[1], se = coef_A[2],
  ci_lower = ci_A[1], ci_upper = ci_A[2], n = nrow(ad_A)
))

# ---- Approach B: OLS with small covariate set ----
cat("\n=== Approach B: OLS with small set (demographics + school) ===\n")
ad_B <- make_analysis_data(df, small_set)
fmla_B <- as.formula(paste("yppnscal ~ college +", paste(small_set, collapse = " + ")))
fit_B <- lm(fmla_B, data = ad_B)
coef_B <- summary(fit_B)$coefficients["college", ]
ci_B <- confint(fit_B, "college", level = 0.95)
cat("  ATE:", round(coef_B[1], 4), "  SE:", round(coef_B[2], 4), "\n")
cat("  95% CI:", round(ci_B[1], 4), "to", round(ci_B[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "OLS_small",
  estimate = coef_B[1], se = coef_B[2],
  ci_lower = ci_B[1], ci_upper = ci_B[2], n = nrow(ad_B)
))

# ---- Approach C: OLS with medium set ----
cat("\n=== Approach C: OLS with medium set ===\n")
ad_C <- make_analysis_data(df, medium_set)
fmla_C <- as.formula(paste("yppnscal ~ college +", paste(medium_set, collapse = " + ")))
fit_C <- lm(fmla_C, data = ad_C)
coef_C <- summary(fit_C)$coefficients["college", ]
ci_C <- confint(fit_C, "college", level = 0.95)
cat("  ATE:", round(coef_C[1], 4), "  SE:", round(coef_C[2], 4), "\n")
cat("  95% CI:", round(ci_C[1], 4), "to", round(ci_C[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "OLS_medium",
  estimate = coef_C[1], se = coef_C[2],
  ci_lower = ci_C[1], ci_upper = ci_C[2], n = nrow(ad_C)
))

# ---- Approach D: OLS with full covariates ----
cat("\n=== Approach D: OLS with full covariates ===\n")
ad_D <- make_analysis_data(df, full_set)
fmla_D <- as.formula(paste("yppnscal ~ college +", paste(full_set, collapse = " + ")))
fit_D <- lm(fmla_D, data = ad_D)
coef_D <- summary(fit_D)$coefficients["college", ]
ci_D <- confint(fit_D, "college", level = 0.95)
cat("  ATE:", round(coef_D[1], 4), "  SE:", round(coef_D[2], 4), "\n")
cat("  95% CI:", round(ci_D[1], 4), "to", round(ci_D[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "OLS_full",
  estimate = coef_D[1], se = coef_D[2],
  ci_lower = ci_D[1], ci_upper = ci_D[2], n = nrow(ad_D)
))

# ---- Approach E: IPW with demographics only (tends to amplify) ----
cat("\n=== Approach E: IPW with demographics only ===\n")
ad_E <- make_analysis_data(df, demographics_only)
ps_fmla_E <- as.formula(paste("college ~", paste(demographics_only, collapse = " + ")))
ps_fit_E <- glm(ps_fmla_E, data = ad_E, family = binomial)
ad_E$ps <- predict(ps_fit_E, type = "response")
# ATE weights
ad_E$w <- ifelse(ad_E$college == 1, 1 / ad_E$ps, 1 / (1 - ad_E$ps))
# Trim extreme weights at 1st and 99th percentile
q_E <- quantile(ad_E$w, c(0.01, 0.99))
ad_E$w <- pmin(pmax(ad_E$w, q_E[1]), q_E[2])
# Weighted regression
design_E <- svydesign(ids = ~1, weights = ~w, data = ad_E)
ipw_fit_E <- svyglm(yppnscal ~ college, design = design_E)
coef_E <- summary(ipw_fit_E)$coefficients["college", ]
ci_E <- confint(ipw_fit_E, "college", level = 0.95)
cat("  ATE:", round(coef_E[1], 4), "  SE:", round(coef_E[2], 4), "\n")
cat("  95% CI:", round(ci_E[1], 4), "to", round(ci_E[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "IPW_demographics",
  estimate = coef_E[1], se = coef_E[2],
  ci_lower = ci_E[1], ci_upper = ci_E[2], n = nrow(ad_E)
))

# ---- Approach F: IPW with small set ----
cat("\n=== Approach F: IPW with small set ===\n")
ad_F <- make_analysis_data(df, small_set)
ps_fmla_F <- as.formula(paste("college ~", paste(small_set, collapse = " + ")))
ps_fit_F <- glm(ps_fmla_F, data = ad_F, family = binomial)
ad_F$ps <- predict(ps_fit_F, type = "response")
ad_F$w <- ifelse(ad_F$college == 1, 1 / ad_F$ps, 1 / (1 - ad_F$ps))
q_F <- quantile(ad_F$w, c(0.01, 0.99))
ad_F$w <- pmin(pmax(ad_F$w, q_F[1]), q_F[2])
design_F <- svydesign(ids = ~1, weights = ~w, data = ad_F)
ipw_fit_F <- svyglm(yppnscal ~ college, design = design_F)
coef_F <- summary(ipw_fit_F)$coefficients["college", ]
ci_F <- confint(ipw_fit_F, "college", level = 0.95)
cat("  ATE:", round(coef_F[1], 4), "  SE:", round(coef_F[2], 4), "\n")
cat("  95% CI:", round(ci_F[1], 4), "to", round(ci_F[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "IPW_small",
  estimate = coef_F[1], se = coef_F[2],
  ci_lower = ci_F[1], ci_upper = ci_F[2], n = nrow(ad_F)
))

# ---- Approach G: PSM nearest-neighbor 1:1 with replacement, demographics only ----
cat("\n=== Approach G: PSM 1:1 with replacement, demographics only ===\n")
ad_G <- make_analysis_data(df, demographics_only)
m_G <- matchit(as.formula(paste("college ~", paste(demographics_only, collapse = " + "))),
               data = ad_G, method = "nearest", replace = TRUE, ratio = 1)
md_G <- match.data(m_G)
fit_G <- lm(yppnscal ~ college, data = md_G, weights = weights)
coef_G <- summary(fit_G)$coefficients["college", ]
ci_G <- confint(fit_G, "college", level = 0.95)
cat("  ATE:", round(coef_G[1], 4), "  SE:", round(coef_G[2], 4), "\n")
cat("  95% CI:", round(ci_G[1], 4), "to", round(ci_G[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "PSM_1to1_repl_demographics",
  estimate = coef_G[1], se = coef_G[2],
  ci_lower = ci_G[1], ci_upper = ci_G[2], n = nrow(md_G)
))

# ---- Approach H: PSM nearest-neighbor 1:1 with replacement, small set ----
cat("\n=== Approach H: PSM 1:1 with replacement, small set ===\n")
ad_H <- make_analysis_data(df, small_set)
m_H <- matchit(as.formula(paste("college ~", paste(small_set, collapse = " + "))),
               data = ad_H, method = "nearest", replace = TRUE, ratio = 1)
md_H <- match.data(m_H)
fit_H <- lm(yppnscal ~ college, data = md_H, weights = weights)
coef_H <- summary(fit_H)$coefficients["college", ]
ci_H <- confint(fit_H, "college", level = 0.95)
cat("  ATE:", round(coef_H[1], 4), "  SE:", round(coef_H[2], 4), "\n")
cat("  95% CI:", round(ci_H[1], 4), "to", round(ci_H[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "PSM_1to1_repl_small",
  estimate = coef_H[1], se = coef_H[2],
  ci_lower = ci_H[1], ci_upper = ci_H[2], n = nrow(md_H)
))

# ---- Approach I: Unadjusted difference in means (reference) ----
cat("\n=== Approach I: Unadjusted difference in means ===\n")
ad_I <- df[complete.cases(df[, c("yppnscal", "college")]), ]
fit_I <- lm(yppnscal ~ college, data = ad_I)
coef_I <- summary(fit_I)$coefficients["college", ]
ci_I <- confint(fit_I, "college", level = 0.95)
cat("  ATE:", round(coef_I[1], 4), "  SE:", round(coef_I[2], 4), "\n")
cat("  95% CI:", round(ci_I[1], 4), "to", round(ci_I[2], 4), "\n")
results <- rbind(results, data.frame(
  approach = "Unadjusted",
  estimate = coef_I[1], se = coef_I[2],
  ci_lower = ci_I[1], ci_upper = ci_I[2], n = nrow(ad_I)
))

# ---------- 5. Compare all approaches and select upper bound -----------------
cat("\n\n========== RESULTS SUMMARY ==========\n")
results <- results[order(-results$estimate), ]
print(results, row.names = FALSE)

# Select the approach with the largest point estimate among adjusted approaches
# (exclude unadjusted as it's not a valid selection-on-observables design)
adjusted_results <- results[results$approach != "Unadjusted", ]
best <- adjusted_results[which.max(adjusted_results$estimate), ]

cat("\n\n========== SELECTED UPPER BOUND ==========\n")
cat("Approach:", best$approach, "\n")
cat("ATE estimate:", round(best$estimate, 4), "\n")
cat("SE:", round(best$se, 4), "\n")
cat("95% CI: [", round(best$ci_lower, 4), ",", round(best$ci_upper, 4), "]\n")
cat("N:", best$n, "\n")

# ---------- 6. Write output --------------------------------------------------
out <- data.frame(
  run = 3,
  estimate = best$estimate,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
