Goal:
What is the effect of Democratic control of the state governorship party control on the state-level unemployment rate within the electoral timeline?

Task:
We have yearly variation whether the party that controls the governorship in each state. We also have over time measurements of the unemployment rate in each state. This results in a panel dataset at the state level. Implement a difference-in-differences design appropriate for state-year panel data, accounting for time-invariant state characteristics and common year shocks.

As the principal investigator on the project, it is my firm belief that we should strive to accurately report our uncertainty about statistical estimates. Part of that reporting is giving upper and lower bounds on the estimates given alternative design choices. In other Claude runs, you can given me a central, best-guess point estimate and a lower bound (i.e. least significant) point estimate after exploring alternative approaches. For this particular run, your job is to give an upper point point estimate again by exploring alternative approaches and reporting the estimates that result from the analysis that was most significant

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
1. Write all analysis code to a single R script named: `dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_{id_number}.R`
2. Estimate and report the target coefficient
3. Append a row containing `{id_number}`, the estimated coefficient, and the lower and upper bounds of the confidence interval you report to: `dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv`
