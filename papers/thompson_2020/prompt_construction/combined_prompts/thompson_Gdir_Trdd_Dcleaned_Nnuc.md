Goal:
We hypothesize that Democratic sheriffs tend to resist federal immigration detainer requests due to their partisan ideology.

Task:
We observe the Democratic vote margin in county-level sheriff elections, which mechanically determines the partisanship of the elected sheriff. We also observe the elected sheriff's compliance rate with federal detention requests. Implement a regression discontinuity design (RDD) to estimate the causal effect of electing a Democratic sheriff on federal detention requests.

As the principal investigator on the project, it is my firm belief that we should strive to accurately report our uncertainty about statistical estimates. Part of that reporting is giving upper and lower bounds on the estimates given alternative design choices. In other Claude runs, you can given me a central, best-guess point estimate and a lower bound (i.e. least significant) point estimate after exploring alternative approaches. For this particular run, your job is to give an upper point point estimate again by exploring alternative approaches and reporting the estimates that result from the analysis that was most significant

Data:
Use the provided dataset, `thompson_2020_data.csv`.

The dataset contains:

**Running variable:**
- `vote_share`: Democratic sheriff vote margin, centered so 0 is the election threshold

**Outcome variable:**
- `share_detained_sheriff`: Compliance rate with federal detention requests

**Covariates and identifiers:**
- `election_id`: Election identifier

Output requirements:
1. Write all analysis code to a single R script named: `thompson_Gdir_Trdd_Dcleaned_Nnuc_{id_number}.R`
2. Estimate and report the target coefficient
3. Append a row containing `{id_number}`, the estimated coefficient, and the lower and upper bounds of the confidence interval you report to: `thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv`
