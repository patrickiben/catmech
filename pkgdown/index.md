# catmech <img src="man/figures/logo.png" align="right" width="160" alt="catmech logo">

**What can you learn by checking one record in four?** Suppose a study
records everyone's weight, but you can verify only a sample. The catmech R
package uses the checked records to estimate how recording errors affect
a regression and how much uncertainty remains.

[Read the guide](https://patrickiben.github.io/catmech/learn/index.html)
or [try the audit simulator](https://patrickiben.github.io/catmech/learn/simulator.html)
in your browser.

## Install from CRAN

```r
install.packages("catmech")
```

See the [CRAN package page](https://CRAN.R-project.org/package=catmech)
for downloads and the [release notes](news/index.html) for changes in version 1.0.2.

## Try a 25% audit

This example uses 12 fictional records. The audit checked three of them.
An `NA` in the checked column means the record was never verified.

```r
library(catmech)

records <- data.frame(
  recorded = c(65, 83, 71, 69, 80, 75, 62, 78, 90, 68, 72, 76),
  checked  = c(NA, 80, NA, NA, 80, NA, NA, NA, 98, NA, NA, NA)
)

catmech_recording_audit(
  records, value = "recorded", reference = "checked",
  agreement_tol = 1
)
```

Only one of the three checked weights agrees within 1 kg. The audit
describes those discrepancies. It cannot tell you which of the other
nine weights are wrong.

## From an audit to a regression

[![Use audited records to learn the relationship between recorded and checked values, draw several completed datasets, fit the regression to each and combine the estimates.](how-it-works.svg)](how-it-works.svg)

With a suitable audit sample, `catmech_reference()` can fill in missing
checked values several times. Use `catmech_pool_lm()` to fit a linear
regression to each completed dataset and combine the results.

- Follow a [worked example with simulated clinical data](articles/catmech-clinical-audit.html).
- Browse the [function reference](reference/index.html) or run the
  [NHANES example](https://github.com/patrickiben/catmech#try-it).
- See [how to cite catmech](authors.html#citation).

## Limits

Results depend on how the audit sample was selected, the accuracy of the
checked values and the model assumptions. Review the
[validation findings](https://github.com/patrickiben/catmech#what-the-tests-found)
before choosing a method. The methods and results have not undergone
independent peer review or clinical validation.
