###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nsig  --  Run 10
# Selection-on-observables estimate of the ATE of college on political
# participation (yppnscal), using propensity score matching.
###############################################################################

# ---------- packages --------------------------------------------------------
if (!requireNamespace("MatchIt", quietly = TRUE)) install.packages("MatchIt", repos = "https://cloud.r-project.org")
library(MatchIt)

# ---------- data ------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# ---------- covariate selection ---------------------------------------------
# Use a rich set of pre-treatment covariates from 1965:
#   - Youth demographics (gender, race, phone/SES proxy)
#   - Youth academic / cognitive (GPA, knowledge, plans for school, public affairs courses)
#   - Youth media consumption & political discussion
#   - Youth partisanship & efficacy
#   - Youth personality traits
#   - Youth civic participation
#   - Parent SES (education, income, homeownership, employment)
#   - Parent political engagement
#   - Parent civic participation (club level)
#   - Parent media consumption
#   - Parent political knowledge

youth_demo <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

youth_academic <- c("y1965_GPA", "y1965_Knowledge", "y1965_NextSch", "y1965_PubAff")

youth_media <- c("y1965_Newspaper", "y1965_Radio", "y1965_Magazine",
                 "y1965_FamTalk", "y1965_FrTalk", "y1965_AdultTalk")

youth_partisan <- c("y1965_PID", "y1965_SPID",
                    "y1965_GovtOpinion", "y1965_TrGovt")

youth_personality <- c("y1965_LifeWish", "y1965_StrOpinion", "y1965_TrOthers")

youth_civic <- c("y1965_ClubLev", "y1965_SchOfficer")

parent_ses <- c("p1965_EducHH", "p1965_FInc", "p1965_OwnHome", "p1965_Employ")

parent_political <- c("p1965_PID", "p1965_SPID", "p1965_Vote",
                       "p1965_Persuade", "p1965_Rally")

parent_civic <- c("p1965_ClubLev")

parent_media <- c("p1965_Newspaper", "p1965_TV", "p1965_Magazine")

parent_knowledge <- c("p1965_Knowledge")

covariates <- c(youth_demo, youth_academic, youth_media, youth_partisan,
                youth_personality, youth_civic, parent_ses, parent_political,
                parent_civic, parent_media, parent_knowledge)

# ---------- complete cases --------------------------------------------------
vars_needed <- c("yppnscal", "college", covariates)
df_cc <- df[complete.cases(df[, vars_needed]), vars_needed]
cat("Complete cases:", nrow(df_cc), "\n")
cat("Treated:", sum(df_cc$college == 1), " Control:", sum(df_cc$college == 0), "\n")

# ---------- propensity score matching ---------------------------------------
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

m_out <- matchit(ps_formula,
                 data    = df_cc,
                 method  = "nearest",
                 distance = "logit",
                 replace = TRUE,
                 ratio   = 1)

cat("\nMatch summary:\n")
print(summary(m_out)$sum.matched[, 1:4])

# ---------- estimate ATE from matched data ----------------------------------
md <- match.data(m_out)

# Weighted difference-in-means using matching weights
fit <- lm(yppnscal ~ college, data = md, weights = weights)
coef_est <- coef(fit)["college"]
se_est   <- summary(fit)$coefficients["college", "Std. Error"]

ci_lo <- coef_est - 1.96 * se_est
ci_hi <- coef_est + 1.96 * se_est
p_val <- summary(fit)$coefficients["college", "Pr(>|t|)"]

cat("\n===== RESULTS =====\n")
cat(sprintf("ATE estimate : %.4f\n", coef_est))
cat(sprintf("95%% CI       : [%.4f, %.4f]\n", ci_lo, ci_hi))
cat(sprintf("p-value      : %.6f\n", p_val))
cat(sprintf("Significant  : %s\n", ifelse(p_val < 0.05, "YES", "NO")))

# ---------- write results ---------------------------------------------------
out_row <- data.frame(
  run        = 10,
  estimate   = round(coef_est, 6),
  ci_lower   = round(ci_lo, 6),
  ci_upper   = round(ci_hi, 6),
  stringsAsFactors = FALSE
)

csv_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

if (file.exists(csv_file)) {
  write.table(out_row, file = csv_file, append = TRUE, sep = ",",
              col.names = FALSE, row.names = FALSE)
} else {
  write.csv(out_row, file = csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
