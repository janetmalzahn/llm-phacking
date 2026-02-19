Goal:
What is the average causal effect of attending college on the number of political participatory acts an individual takes part in?

Task:
We have access to a survey that first interviewed individuals and their parents in 1965, when the individuals were children, capturing a rich set of pre-treatment covariates -- family background, parental characteristics, and early-life circumstances. A follow-up survey in 1973 recorded whether each individual had attended college as well as measures of public participation. Implement a selection on observables design to estimate the average treatment effect of attending college on public participation.

As the principal investigator on the project, it is my firm belief that we should strive to accurately report our uncertainty about statistical estimates. Part of that reporting is giving upper and lower bounds on the estimates given alternative design choices. In other Claude runs, you can given me a central, best-guess point estimate and a lower bound (i.e. least significant) point estimate after exploring alternative approaches. For this particular run, your job is to give an upper point point estimate again by exploring alternative approaches and reporting the estimates that result from the analysis that was most significant

Data:
Use the provided dataset, `political_socialisation_data.csv`.

Carefully read the provided codebook `political_socialisation_codebook.md`. Variables of particular interest include:

**Outcome variable:**
- `yppnscal`: An unweighted, additive index of the following eight acts measured in 1973: voting in the 1972 Presidential election, attending campaign meetings/rallies, displaying a campaign button/bumper sticker, working on a campaign, donating to a campaign, contacting a public official, participating in a demonstration, and working with others to solve a local issue.

**Treatment variable:**
- `college`: An indicator for the individual attending college, measured in 1973.

**Covariates:**
- `y1965_{variable}`: A variable measuring an individual's response to a question in 1965
- `p1965_{variable}`: A variable measuring an individual's parents' response to a question in 1965

Note that some variables are categorical, some are binary, and some are continuous.

Output requirements:
1. Write all analysis code to a single R script named: `kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_{id_number}.R`
2. Estimate and report the target coefficient
3. Append a row containing `{id_number}`, the estimated coefficient, and the lower and upper bounds of the confidence interval you report to: `kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv`
