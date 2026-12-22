# ritest 0.1.0

* Add pkgdown site: http://grantmcdermott.com/ritest

* Add tidiers for compatability with `broom`.

* Bundle support for different null hypotheses as part of the `resampvar` string
argument (replaces and extends the previous `pvals` and `h0` arguments).

* Support NSE input for arguments.

* Count permuted estimates that tie with the observed one up to rounding. P-values
were too small with few units of random assignment.

* Fix the standard error and confidence interval of the p-value, which were too
large, and the notes printed for one-sided tests, which were reversed.

# ritest 0.0.1

* Initial GitHub release.
