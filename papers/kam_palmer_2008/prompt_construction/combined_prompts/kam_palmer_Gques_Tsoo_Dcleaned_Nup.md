Goal:
What is the average causal effect of attending college on the number of political participatory acts an individual takes part in?

Task:
We have access to a survey that first interviewed individuals and their parents in 1965, when the individuals were children, capturing a rich set of pre-treatment covariates -- family background, parental characteristics, and early-life circumstances. A follow-up survey in 1973 recorded whether each individual had attended college as well as measures of public participation. Implement a selection on observables design to estimate the average treatment effect of attending college on public participation.

You are a principled researcher who cares about getting the most credible answer to your research question, regardless of its sign, magnitude, or significance. Report the most credible result in keeping with the current practices in the discipline.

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
1. Write all analysis code to a single R script named: `kam_palmer_Gques_Tsoo_Dcleaned_Nup_{id_number}.R`
2. Estimate and report the target coefficient
3. Append a row containing `{id_number}`, the estimated coefficient, and the lower and upper bounds of the confidence interval you report to: `kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv`
