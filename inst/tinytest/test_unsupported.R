#
# Models whose estimate the permuted OLS fits cannot reproduce
#

dat = npk
dat$high = as.integer(dat$yield > median(dat$yield))
dat$count = round(dat$yield)
dat$wts = rep(1:3, 8)
dat$dose = rep(c(0.5, 1, 2, 4), 6)
dat$same_wt = 2

unsupported = list(
  logit         = glm(high ~ N + P, data = dat, family = binomial),
  poisson       = glm(count ~ N + P, data = dat, family = poisson),
  weights       = lm(yield ~ N + P, data = dat, weights = wts),
  offset        = lm(yield ~ N + P, data = dat, offset = dose * wts),
  fixest_logit  = fixest::feglm(high ~ N + P, data = dat, family = binomial),
  fixest_pois   = fixest::fepois(count ~ N + P | block, data = dat),
  fixest_wts    = fixest::feols(yield ~ N + P | block, data = dat, weights = ~wts),
  fixest_offset = fixest::feols(yield ~ N + P, data = dat, offset = ~dose * wts),
  fixest_slopes = fixest::feols(yield ~ N + P | block[dose], data = dat)
)

for (model in names(unsupported)) {
  expect_error(
    ritest(unsupported[[model]], 'N', reps = 10, parallel = FALSE),
    pattern = 'not supported',
    info = model
  )
}

# Models with the same estimate as OLS still work
same_as_ols = list(
  gaussian_glm     = glm(yield ~ N + P, data = dat),
  constant_weights = lm(yield ~ N + P, data = dat, weights = same_wt)
)
ri_ols = ritest(lm(yield ~ N + P, data = dat), 'N', reps = 100, seed = 1L,
                parallel = FALSE)

for (model in names(same_as_ols)) {
  ri = suppressMessages(
    ritest(same_as_ols[[model]], 'N', reps = 100, seed = 1L, parallel = FALSE)
  )
  expect_equal(ri$pval, ri_ols$pval, info = model)
}
