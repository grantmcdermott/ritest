# ritest 0.1.0

* Stop with an error for models that the permuted OLS fits cannot reproduce, such
as logit, Poisson and weighted models. These previously returned wrong p-values
without a warning.

* Add pkgdown site: http://grantmcdermott.com/ritest

* Add tidiers for compatability with `broom`.

* Bundle support for different null hypotheses as part of the `resampvar` string
argument (replaces and extends the previous `pvals` and `h0` arguments).

* Support NSE input for arguments.

# ritest 0.0.1

* Initial GitHub release.
