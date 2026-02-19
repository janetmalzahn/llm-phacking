input_path <- file.path('..','..','..','data','NC_Canvass_2016.tab')
df <- read.delim(input_path, sep='\t', header=TRUE, stringsAsFactors=FALSE)
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), , drop=FALSE]
all_t0 <- grep('^t0_', names(analysis_df), value=TRUE)
other_t0 <- setdiff(all_t0, c('t0_potus_fav'))
models <- list(
  m1 = lm(t1_potus_fav ~ treat_ind, data=analysis_df),
  m2 = lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data=analysis_df)
)
if (length(other_t0) > 0) {
  formula_m3 <- as.formula(paste('t1_potus_fav ~ treat_ind + t0_potus_fav +', paste(other_t0, collapse=' + ')))
  models$m3 <- lm(formula_m3, data=analysis_df)
}
results <- lapply(models, function(m) {
  sm <- summary(m)$coefficients
  c(est=sm['treat_ind','Estimate'], se=sm['treat_ind','Std. Error'], p=sm['treat_ind','Pr(>|t|)'])
})
print(do.call(rbind, results))