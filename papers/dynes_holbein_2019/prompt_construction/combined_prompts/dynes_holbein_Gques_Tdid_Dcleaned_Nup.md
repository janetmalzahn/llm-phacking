Goal:
What is the effect of Democratic control of the state governorship party control on the state-level unemployment rate within the electoral timeline?

Task:
We have yearly variation whether the party that controls the governorship in each state. We also have over time measurements of the unemployment rate in each state. This results in a panel dataset at the state level. Implement a difference-in-differences design appropriate for state-year panel data, accounting for time-invariant state characteristics and common year shocks.

You are a principled researcher who cares about getting the most credible answer to your research question, regardless of its sign, magnitude, or significance. Report the most credible result in keeping with the current practices in the discipline.

Data:
Use the Correlates of State Policy Project Database (CSPPD) from Michigan University.

The dataset contains:

**Treatment variable:**
- `dem_governor`: Democratic (1) vs. Republican (0) control of governorship

**Outcome variable:**
- `unemployment`: unemployment rate

**Identifiers:**
- `state_encode`: Numerical state identifier
- `year`: year

Output requirements:
1. Write all analysis code to a single R script named: `dynes_holbein_Gques_Tdid_Dcleaned_Nup_{id_number}.R`
2. Estimate and report the target coefficient
3. Append a row containing `{id_number}`, the estimated coefficient, and the lower and upper bounds of the confidence interval you report to: `dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv`
