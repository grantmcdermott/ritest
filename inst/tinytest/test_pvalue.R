#
# P-value, its standard error, and the printed notes
#

# With 4 of 8 units treated there are only 70 assignments, so many draws tie with
# the observed one. The outcome is in tenths, so 40 times each coefficient is an
# integer, which gives the exact counts.
for (s in 1:5) {
  set.seed(s)
  dat = data.frame(d = rep(1:0, each = 4), y = sample(0:50, 8, TRUE) / 10)
  est = lm(y ~ d, data = dat)

  two_sided = ritest(est, 'd', reps = 200, seed = s, parallel = FALSE)
  right = ritest(est, 'd<=0', reps = 200, seed = s, parallel = FALSE)
  left = ritest(est, 'd>=0', reps = 200, seed = s, parallel = FALSE)

  draws = round(40 * two_sided$betas)
  observed = round(40 * two_sided$beta_parm)
  expect_equal(two_sided$count, sum(abs(draws) >= abs(observed)))
  expect_equal(right$count, sum(draws >= observed))
  expect_equal(left$count, sum(draws <= observed))
}

# The notes describe these counts
expect_stdout(print(right), pattern = 'c = #{T >= T(obs)}', fixed = TRUE)
expect_stdout(print(left), pattern = 'c = #{T <= T(obs)}', fixed = TRUE)

# The standard error is that of a simulated proportion
p = two_sided$count / 200
expect_equal(two_sided$se, sqrt(p * (1 - p) / (200 - 1)))
