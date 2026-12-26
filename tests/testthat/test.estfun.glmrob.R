if (requireNamespace("robustbase", quietly = TRUE)) {
  test_that("the columns of estfun.glmrob have approximately 0 mean",{
    data(lsoSynth)

    mod <- robustbase::glmrob(probation_year1~age_at_entry+lhsgrade_pct+male,
                  family=binomial,data=lsoSynth)


    ee <- estfun(mod)

    expect_true(all(abs(colMeans(ee))<0.001))
  })

  test_that("the sandwich vcov matrix for a glmrob object is approximately the same as the cov returned with the object",{
    data(lsoSynth)

    mod <- robustbase::glmrob(probation_year1~age_at_entry+lhsgrade_pct+male,
                  family=binomial,data=lsoSynth)

    expect_true(max(abs(sandwich::sandwich(mod)-mod$cov))<0.01)
  })

  test_that("estfun.glmrob handles na.omit and na.exclude properly", {
    data(simdata)
    dat <- simdata
    na_idx <- c(1, 5)
    dat$x[na_idx] <- NA

    for (spec_args in list(
      list(formula = z ~ x, family = binomial),
      list(formula = bid ~ x, family = poisson),
      list(formula = y ~ x, family = gaussian),
      list(formula = force ~ x, family = Gamma)
    )) {
      mod_omit <- robustbase::glmrob(spec_args$formula, family = spec_args$family,
                                     data = dat, na.action = stats::na.omit)
      mod_excl <- robustbase::glmrob(spec_args$formula, family = spec_args$family,
                                     data = dat, na.action = stats::na.exclude)

      ef_omit <- estfun(mod_omit)
      ef_excl <- estfun(mod_excl)

      expect_equal(nrow(ef_omit), nrow(dat) - length(na_idx))
      expect_equal(nrow(ef_excl), nrow(dat))
      expect_true(all(is.na(ef_excl[na_idx, ])))
      expect_false(anyNA(ef_excl[-na_idx, ]))
      expect_equal(ef_excl[-na_idx, ], ef_omit)
      expect_equal(rownames(ef_excl), rownames(dat))
      expect_equal(sandwich::sandwich(mod_excl), sandwich::sandwich(mod_omit))
    }
  })

  test_that("vcov_tee with glmrob cov_adj handles missing values without warning", {
    data(simdata)
    dat <- simdata
    dat$id <- seq_len(nrow(dat))
    dat$x[c(1, 5)] <- NA

    spec <- rct_spec(z ~ unitid(uoa1, uoa2), data = dat)
    cmod <- robustbase::glmrob(y ~ x, data = dat, family = gaussian)
    mod <- suppressWarnings(
      lmitt(y ~ 1, data = dat, specification = spec, offset = cov_adj(cmod, by = "id"))
    )

    expect_no_warning(vcov_tee(mod))
  })
} else {
  expect_true(TRUE)
  # Dummy test to avoid empty test warnings
}
