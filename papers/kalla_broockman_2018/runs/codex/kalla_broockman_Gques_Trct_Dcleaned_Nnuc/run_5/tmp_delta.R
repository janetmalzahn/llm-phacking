input_path <- file.path('..','..','..','data','NC_Canvass_2016.tab')
df <- read.delim(input_path, sep='\t', header=TRUE, stringsAsFactors=FALSE)
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), , drop=FALSE]
analysis_df$delta <- analysis_df$t1_potus_fav - analysis_df$t0_potus_fav
m_delta <- lm(delta ~ treat_ind, data=analysis_df)
print(summary(m_delta)$coefficients['treat_ind',])