# Changelog

## radEmu (development version)

### Bug fixes

- Score tests now respect a non-default `constraint_param` when the null
  model is fit with the `"discrete"` algorithm, which is the default for
  designs with only discrete covariates and fewer than 150 taxa.
  Previously this algorithm always used the default
  `constraint_param = 0.1`, so with any other value it tested a
  different null hypothesis than the one requested and could return
  incorrect score statistics and p-values. Results with the default
  `constraint_param` are unchanged.
  ([\#202](https://github.com/statdivlab/radEmu/issues/202))

## radEmu 2.4.0.0

This is a minor release with some speed-ups and additional flexibility.

For designs with only discrete covariates, estimates are now computed in
closed form rather than iteratively.

There is also a new argument `estimates_only` in
[`emuFit()`](https://statdivlab.github.io/radEmu/reference/emuFit.md):
`estimates_only = TRUE` returns parameter estimates without confidence
intervals or score tests.

## radEmu 2.3.0.0

This is a minor release that updates the algorithms to estimate
parameters under the alternate and null hypotheses for designs with only
discrete covariates. These new algorithms are faster and more stable in
most cases. Initial code was developed with assistance from ChatGPT,
although final code and responsibility remain with the package owners.

## radEmu 2.2.0.0

This is a minor release that changes the algorithm used to estimate
parameters under the null hypothesis in score tests depending on the
identifiability constraint that is used. All functions are backwards
compatible, but there are major changes in the back-end, which may lead
to small changes in results of analyses compared to those that were run
before this update. Initial code was developed with assistance from
ChatGPT, although final code and responsibility remain with the package
owners.

### Changes

A different algorithm is used by default to estimate parameters under
the null hypothesis. This algorithm is typically faster and more likely
to converge to a solution.

Additionally, a `control` argument list is added to
[`emuFit()`](https://statdivlab.github.io/radEmu/reference/emuFit.md),
which includes many arguments that relate to algorithms and convergence.
This is not a breaking change because using these arguments outside of
the `control` list will not lead to an error. The goal of this is to
clarify documentation.

## radEmu 2.1.1.0

This is a minor release that exports the functions
[`pseudohuber_median()`](https://statdivlab.github.io/radEmu/reference/pseudohuber_median.md)
and
[`dpseudohuber_median_dx()`](https://statdivlab.github.io/radEmu/reference/dpseudohuber_median_dx.md),
which calculate the pseudo-Huber smoothed median and its derivative.
These are the default constraint functions used in `radEmu`.

## radEmu 2.0.0.0

This is a major release that speeds up score tests, and forces the user
to clarify that they wish to perform score tests. It makes the default
behaviour faster, but is not backwards compatible.

### Breaking changes

- The argument `test_kj` is now required for
  [`emuFit()`](https://statdivlab.github.io/radEmu/reference/emuFit.md)
  when `run_score_tests = TRUE` (the default). Previous default behavior
  was to run score tests for every parameter, which can be very time
  consuming(and can easily be parallelized). This change forces the user
  to explicitly state what tests they would like to run, significantly
  decreasing unnecessary computation.

### Additional changes

- We have also streamlined estimation under the null, leading to
  improved convergence and reduced computation.
