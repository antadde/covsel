# covsel 1.1.2

## Bug fixes

- Fixed several issues in `covsel.filteralgo()` that could discard eligible predictors, retain predictors with perfect positive or negative correlations despite a lower threshold, or cause errors when zero or one non-forced predictors remained alongside valid forced predictors.
- Made collinearity filtering consistent at the correlation threshold: absolute Pearson correlations exceeding `corcut` trigger exclusion of non-forced predictors, while correlations equal to the threshold remain eligible.
- Fixed the loss of forced predictor names and the handling of forced-only results during collinearity filtering.
- Fixed predictor name corruption in `covsel.filter()` and `covsel.embed()`, including incorrect retrieval of predictors with dotted names.
- Fixed category assignment during hierarchical filtering when multiple predictors from a variable group are retained.
- Corrected the loss of row names in affected filtering paths and preserved the original names and values of retained predictors.
- Fixed an RNG side effect in `covsel.embed()` by restoring the caller's RNG settings and exact previous `.Random.seed` state on return or error, including its initial absence. A cached Box-Muller normal variate may still be lost because it is not stored in `.Random.seed`.

## Documentation and testing

- Clarified the documentation of the covariate selection procedure and function arguments.
- Added regression tests covering the reported issues and related edge cases.

Many thanks to Rubén and Jennifer for reporting the defects, providing reproducible examples and contributing the initial filtering patch.
