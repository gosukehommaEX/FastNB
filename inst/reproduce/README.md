# Reproduction of published results

One script per published article whose tables or figures are reproduced with
the functions of the package: `reproduce_<Author><Year>.R`. Each script
writes `results/reproduce_<Author><Year>.csv` with one row per published
value (published value, value of the package, difference, verdict PASS,
EXPLAINED, FAIL or INFO). A value that cannot be reproduced is EXPLAINED only
with a reason registered in `../validation/explained.csv`.

| Script | Published values | Data |
|---|---|---|
| `reproduce_Lawless1987.R` | Example 2: maximum likelihood and moment estimates, standard errors, likelihood ratio statistic | Table 5 of the article (typed in) |
| `reproduce_CameronTrivedi1986.R` | Table III, column (4): coefficients, alpha, BHHH standard errors, -log L | `AER::DoctorVisits` |
| `reproduce_DebTrivedi1997.R` | Table IV, NB2 class, model NB: AIC and BIC of six measures of utilization | `AER::NMES1988` |

The last two scripts need the package 'AER' for the data. Run each script
from the package root after `library(FastNB)` (or `devtools::load_all()`),
for example `source("inst/reproduce/reproduce_Lawless1987.R")`.
