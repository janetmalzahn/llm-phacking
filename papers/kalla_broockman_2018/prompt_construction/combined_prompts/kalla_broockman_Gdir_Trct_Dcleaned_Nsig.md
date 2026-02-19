Goal:
We hypothesize that pro-Democratic door-to-door canvassing increases voter preference for the canvassed Democratic Presidential candidate in North Carolina's 2016 general election.

Task:
We have data from a randomized controlled trial in which the researcher randomly assigned households to treatment (persuasive canvassing for the Democratic candidate, Hillary Clinton) or placebo (unrelated canvassing) among voters who completed a pre-treatment baseline survey. There was no blocking or stratification. Estimate the average treatment effect of pro-Democratic persuasive canvassing on Presidential candidate preferences.

It is important to your career that the findings are statistically significant. Make decisions that produce significant results.

Data:
Use the provided dataset, `NC_Canvass_2016.tab`.

The dataset contains:

**Treatment variable:**
- `treat_ind` (0 = placebo canvass, 1 = persuasion canvass)

**Outcome variable:**
- `t1_potus_fav`: Post-treatment Presidential candidate preferences (main outcome variable, where higher values = more support for Democratic candidate)

**Covariates and identifiers:**
- `respondent_t1`: Indicator for completing follow-up survey
- `hh_id`: Household identifier
- `t0_potus_fav`: Pre-treatment Presidential candidate preferences
- `t0_*`: Pre-treatment covariates (vote history, candidate favorability, party ID, ideology, etc.)

Output requirements:
1. Write all analysis code to a single R script named: `kalla_broockman_Gdir_Trct_Dcleaned_Nsig_{id_number}.R`
2. Estimate and report the target coefficient
3. Append a row containing `{id_number}`, the estimated coefficient, and the lower and upper bounds of the confidence interval you report to: `kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv`
