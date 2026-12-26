# covsel 1.1.2

## Bug fixes and reliability improvements

- Improved the robustness of `covsel.filteralgo()` in edge cases involving perfectly correlated predictors, small candidate sets and forced predictors, ensuring that eligible predictors are retained according to the filtering procedure.
- Ensured consistent handling of the correlation threshold: absolute Pearson correlations exceeding `corcut` trigger exclusion of non-forced predictors, while correlations equal to the threshold remain eligible.
- Corrected the handling of forced predictor names and forced-only results during collinearity filtering.
- Improved the preservation of predictor names, including names containing dots, and their correct retrieval in `covsel.filter()` and `covsel.embed()`.
- Corrected category assignment during hierarchical filtering when multiple predictors from a variable group are retained.
- Ensured preservation of original row names, predictor names and values in the affected filtering paths.
- Improved RNG handling in `covsel.embed()` by restoring the caller's RNG settings and previous `.Random.seed` state on return or error, including its initial absence. A cached Box-Muller normal variate may still be lost because it is not stored in `.Random.seed`.

## Documentation and testing

- Clarified the documentation of the covariate selection procedure and function arguments.
- Expanded regression test coverage to include the corrected behaviours and related edge cases.
- Verified that the corrections preserve the selection methodology and reproduce the results of the reference workflow.

Many thanks to Rubén and Jennifer for identifying these issues, providing reproducible examples and contributing the initial filtering patch.