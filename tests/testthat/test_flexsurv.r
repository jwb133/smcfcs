library(smcfcs)
library(survival)
context("Flexible parametric proportional hazards model testing")

test_that("Flexsurv imputation of missing normal covariate is approximately unbiased", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- z + rnorm(n)
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
        smformula = "Surv(t, d)~x+z",
        method = c("", "", "norm", ""),
        k=2
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z, k=2))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CI includes true value
      (MIcombineRes$`(lower`[5] < 1) & (MIcombineRes$`upper)`[5]>1)
    },
    TRUE
  )

})

test_that("Flexsurv imputation of missing binary covariate is approximately unbiased", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "logreg", ""),
                              k=2
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z, k=2))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CI includes true value
      (MIcombineRes$`(lower`[5] < 1) & (MIcombineRes$`upper)`[5]>1)
    },
    TRUE
  )

})

test_that("Flexsurv imputation of censored times checks", {
  # check that event indicator equals 1 for all
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "logreg", ""),
                              k=2,
                              imputeTimes=TRUE,
                              m=1
      )
      identical(mean(imps$impDatasets[[1]]$d),1)
    },
    TRUE
  )

})


test_that("Flexsurv imputation of missing binary covariate is approximately unbiased,
          imputing covariate and censored times", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "logreg", ""),
                              k=2,
                              imputeTimes=TRUE
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      # note that in the following fits flexsurvspline will choose knots based
      # on the obs+imputed event times in the imputed datasets, rather than in the
      # original obs times (which is what smcfcs.flexsurv has done above)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z, k=2))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CI includes true value
      (MIcombineRes$`(lower`[5] < 1) & (MIcombineRes$`upper)`[5]>1)
    },
    TRUE
  )

})



test_that("Flexsurv imputation, imputing covariate and censored times,
          passing new common censoring time. Check censoring is as specified", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      c <- rexp(n)
      d <- 1 * (t < c)
      t[d==0] <- c[d==0]
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "logreg", ""),
                              k=2,
                              imputeTimes=TRUE,
                              censtime=10,
                              m=1
      )
      identical(mean(imps$impDatasets[[1]]$t[imps$impDatasets[[1]]$d==0]),10)
    },
    TRUE
  )
})

test_that("Flexsurv imputation, imputing covariate and censored times,
          passing new vector of censorings. Check censoring is as specified", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      c <- rexp(n)
      d <- 1 * (t < c)
      t[d==0] <- c[d==0]
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "logreg", ""),
                              k=2,
                              imputeTimes=TRUE,
                              censtime=t[d==0]+0.1,
                              m=1
      )
      identical(mean(imps$impDatasets[[1]]$t[imps$impDatasets[[1]]$d==0]),
                mean(t[imps$impDatasets[[1]]$d==0]+0.1))
    },
    TRUE
  )
})

test_that("Flexsurv imputation, imputing censored times only. Check it runs.", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      c <- rexp(n)
      d <- 1 * (t < c)
      t[d==0] <- c[d==0]

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "", ""),
                              k=2,
                              imputeTimes=TRUE,
                              censtime=t[d==0]+0.1,
                              m=1
      )
      identical(mean(imps$impDatasets[[1]]$t[imps$impDatasets[[1]]$d==0]),
                mean(t[imps$impDatasets[[1]]$d==0]+0.1))
    },
    TRUE
  )
})

test_that("Flexsurv imputation of missing binary covariate is approximately unbiased,
          imputing covariate and censored times, originalKnots=FALSE", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "logreg", ""),
                              k=2,
                              imputeTimes=TRUE,
                              originalKnots=FALSE
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z, k=2))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CI includes true value
      (MIcombineRes$`(lower`[5] < 1) & (MIcombineRes$`upper)`[5]>1)
    },
    TRUE
  )

})

test_that("Flexsurv imputation errors if NA in event time variable", {
            skip_on_cran()
            expect_error(
              {
                set.seed(1234)
                n <- 1000
                z <- rnorm(n)
                x <- 1*(runif(n)<plogis(z))
                t <- -log(runif(n)) / (1 * exp(x + z))
                d <- 1 * (t < 10)
                t[d == 0] <- 10
                x[(runif(n) < 0.5)] <- NA
                t[1] <- NA

                simData <- data.frame(t, d, x, z)

                imps <- smcfcs.flexsurv(simData,
                                        smformula = "Surv(t, d)~x+z",
                                        method = c("", "", "logreg", ""),
                                        k=2,
                                        imputeTimes=TRUE,
                                        originalKnots=FALSE
                )
              }
            )

})

test_that("Flexsurv imputation errors if NA in event indicator variable", {
  skip_on_cran()
  expect_error(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA
      d[1] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z",
                              method = c("", "", "logreg", ""),
                              k=2,
                              imputeTimes=TRUE,
                              originalKnots=FALSE
      )
    }
  )

})


test_that("Flexsurv imputation errors if time-varying effect used for fully obs cts cov", {
  skip_on_cran()
  expect_error(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      z[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(z)",
                              method = c("", "", "", "norm"),
                              k=2
      )
    }
    )

})

test_that("Flexsurv imputation doesn't error if time-varying effect used for fully obs cts cov", {
  skip_on_cran()
  expect_error(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(z)",
                              method = c("", "", "logreg", ""),
                              k=2
      )
    }
  , NA)

})


test_that("Flexsurv imputation doesn't error if time-varying effect used for partial binary cov", {
  skip_on_cran()
  expect_error(
    {
      set.seed(1234)
      n <- 1000
      z <- rnorm(n)
      x <- 1*(runif(n)<plogis(z))
      t <- -log(runif(n)) / (1 * exp(x + z))
      d <- 1 * (t < 10)
      t[d == 0] <- 10
      x[(runif(n) < 0.5)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(x)",
                              method = c("", "", "logreg", ""),
                              k=2
      )
    }
    , NA)

})

test_that("Flexsurv imputation of normal covariate with time-varying effect (MH) runs", {
  skip_on_cran()
  set.seed(1234)
  n <- 200
  z <- rnorm(n)
  x <- z + rnorm(n)
  t <- -log(runif(n)) / (1 * exp(x + z))
  d <- 1 * (t < 10)
  t[d == 0] <- 10
  x[(runif(n) < 0.5)] <- NA
  simData <- data.frame(t, d, x, z)

  expect_error(
    imps <- smcfcs.flexsurv(simData,
                            smformula = "Surv(t, d)~x+z+gamma1(x)",
                            method = c("", "", "norm", ""),
                            k = 1, m = 2, numit = 2
    ),
    NA
  )
  # all missing x values have been imputed in every dataset
  expect_true(all(sapply(imps$impDatasets, function(dat) !any(is.na(dat$x)))))
})

test_that("Flexsurv imputation of normal covariate with time-varying effect (MH) is approximately unbiased", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(6123)
      n <- 10000
      z <- rnorm(n)
      x <- 0.5 * z + rnorm(n, sd = 0.5)
      # log H(t|x,z) = x + z + (2 + 0.5x) log(t), i.e. flexsurvspline k=0 model with
      # gamma0=0, gamma1=2, x=1, z=1, gamma1(x)=0.5
      shape <- 2 + 0.5 * x
      t <- (-log(runif(n)) / exp(x + z))^(1 / shape)
      d <- 1 * (t < 2)
      t[d == 0] <- 2
      # MAR given z and d, roughly 50% missing; complete case analysis is biased
      x[runif(n) < plogis(-1 + z + d)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(x)",
                              method = c("", "", "norm", ""),
                              k = 0, m = 10, numit = 10
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z + gamma1(x), k = 0))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CIs include true values
      truth <- c(x = 1, z = 1, "gamma1(x)" = 0.5)
      all((MIcombineRes[names(truth), "(lower"] < truth) &
            (MIcombineRes[names(truth), "upper)"] > truth))
    },
    TRUE
  )
})


test_that("Flexsurv imputation of binary covariate with time-varying effect (MH) is approximately unbiased", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(6123)
      n <- 10000
      x <- 1*(runif(n)<0.5)
      z <- x+rnorm(n)
      # log H(t|x,z) = x + z + (2 + 0.5x) log(t), i.e. flexsurvspline k=0 model with
      # gamma0=0, gamma1=2, x=1, z=1, gamma1(x)=0.5
      shape <- 2 + 0.5 * x
      t <- (-log(runif(n)) / exp(x + z))^(1 / shape)
      d <- 1 * (t < 2)
      t[d == 0] <- 2
      # MAR given z and d, roughly 58% missing; complete case analysis is biased
      x[runif(n) < plogis(-1 + z + d)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(x)",
                              method = c("", "", "logreg", ""),
                              k = 0, m = 10, numit = 10
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z + gamma1(x), k = 0))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CIs include true values
      truth <- c(x = 1, z = 1, "gamma1(x)" = 0.5)
      all((MIcombineRes[names(truth), "(lower"] < truth) &
            (MIcombineRes[names(truth), "upper)"] > truth))
    },
    TRUE
  )
})

test_that("Flexsurv imputation of Poisson covariate with time-varying effect (MH) is approximately unbiased", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(7213)
      n <- 10000
      z <- rnorm(n)
      x <- rpois(n, exp(0.3 + 0.3 * z))
      # log H(t|x,z) = 0.5x + z + (1.5 + 0.3x) log(t), i.e. flexsurvspline k=0 model with
      # gamma0=0, gamma1=1.5, x=0.5, z=1, gamma1(x)=0.3
      shape <- 1.5 + 0.3 * x
      t <- (-log(runif(n)) / exp(0.5 * x + z))^(1 / shape)
      d <- 1 * (t < 2)
      t[d == 0] <- 2
      # MAR given z and d, roughly 50% missing; complete case analysis is biased
      x[runif(n) < plogis(-1 + z + d)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(x)",
                              method = c("", "", "poisson", ""),
                              k = 0, m = 10, numit = 10
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z + gamma1(x), k = 0))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CIs include true values
      truth <- c(x = 0.5, z = 1, "gamma1(x)" = 0.3)
      all((MIcombineRes[names(truth), "(lower"] < truth) &
            (MIcombineRes[names(truth), "upper)"] > truth))
    },
    TRUE
  )
})

test_that("Flexsurv imputation of binary covariate with time-varying effect, spline baseline (k=2), is approximately unbiased", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(2026)
      n <- 10000
      z <- rnorm(n)
      x <- 1 * (runif(n) < plogis(z))
      # Royston-Parmar spline model with knots (on log time scale):
      # log H(t|x,z) = s(log t; gamma) + x + z + 0.25 x log(t)
      kn <- log(c(0.05, 0.4, 1, 3))
      G <- cbind(0 + x + z, 1.5 + 0.25 * x, 0.15, -0.35)
      t <- flexsurv::rsurvspline(n, gamma = G, knots = kn)
      d <- 1 * (t < 1.5)
      t[d == 0] <- 1.5
      # MAR given z and d, roughly 50% missing; complete case analysis is biased
      x[runif(n) < plogis(-1 + z + d)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(x)",
                              method = c("", "", "logreg", ""),
                              k = 2, m = 10, numit = 10
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z + gamma1(x), k = 2))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CIs include true values
      truth <- c(x = 1, z = 1, "gamma1(x)" = 0.25)
      all((MIcombineRes[names(truth), "(lower"] < truth) &
            (MIcombineRes[names(truth), "upper)"] > truth))
    },
    TRUE
  )
})

test_that("Flexsurv imputation of normal covariate with time-varying effect (MH), spline baseline (k=2), is approximately unbiased", {
  skip_on_cran()
  expect_equal(
    {
      set.seed(2026)
      n <- 10000
      z <- rnorm(n)
      x <- 0.5 * z + rnorm(n, sd = 0.5)
      # Royston-Parmar spline model with knots (on log time scale):
      # log H(t|x,z) = s(log t; gamma) + x + z + 0.25 x log(t)
      kn <- log(c(0.05, 0.4, 1, 3))
      G <- cbind(0 + x + z, 1.5 + 0.25 * x, 0.15, -0.35)
      t <- flexsurv::rsurvspline(n, gamma = G, knots = kn)
      d <- 1 * (t < 1.5)
      t[d == 0] <- 1.5
      # MAR given z and d, roughly 50% missing; complete case analysis is biased
      x[runif(n) < plogis(-1 + z + d)] <- NA

      simData <- data.frame(t, d, x, z)

      imps <- smcfcs.flexsurv(simData,
                              smformula = "Surv(t, d)~x+z+gamma1(x)",
                              method = c("", "", "norm", ""),
                              k = 2, m = 10, numit = 10
      )
      library(mitools)
      impobj <- imputationList(imps$impDatasets)
      models <- with(impobj, flexsurv::flexsurvspline(Surv(t, d) ~ x + z + gamma1(x), k = 2))
      MIcombineRes <- summary(MIcombine(models))
      # 95% CIs include true values
      truth <- c(x = 1, z = 1, "gamma1(x)" = 0.25)
      all((MIcombineRes[names(truth), "(lower"] < truth) &
            (MIcombineRes[names(truth), "upper)"] > truth))
    },
    TRUE
  )
})

test_that("Flexsurv imputation of latnorm covariate with time-varying effect (MH) runs", {
  skip_on_cran()
  set.seed(1234)
  n <- 500
  z <- rnorm(n)
  x <- 0.5 * z + rnorm(n, sd = 0.5)
  w1 <- x + rnorm(n, sd = 0.5)
  w2 <- x + rnorm(n, sd = 0.5)
  shape <- 2 + 0.5 * x
  t <- (-log(runif(n)) / exp(x + z))^(1 / shape)
  d <- 1 * (t < 2)
  t[d == 0] <- 2
  x <- rep(NA, n)
  simData <- data.frame(t, d, x, w1, w2, z)

  # x (column 3) is measured with error by w1 and w2 (columns 4 and 5)
  errMat <- matrix(0, nrow = 6, ncol = 6)
  errMat[3, c(4, 5)] <- 1

  expect_error(
    imps <- smcfcs.flexsurv(simData,
                            smformula = "Surv(t, d)~x+z+gamma1(x)",
                            method = c("", "", "latnorm", "", "", ""),
                            errorProneMatrix = errMat,
                            k = 0, m = 2, numit = 5
    ),
    NA
  )
  expect_true(all(sapply(imps$impDatasets, function(dat) !any(is.na(dat$x)))))
})

test_that("Flexsurv: covariate entering a passive variable with time-varying effect uses MH and runs", {
  skip_on_cran()
  set.seed(1234)
  n <- 500
  z <- rnorm(n)
  x <- 0.5 * z + rnorm(n, sd = 0.5)
  xsq <- x^2
  shape <- 2 + 0.2 * xsq
  t <- (-log(runif(n)) / exp(x + 0.5 * xsq + z))^(1 / shape)
  d <- 1 * (t < 2)
  t[d == 0] <- 2
  x[runif(n) < 0.5] <- NA
  xsq <- x^2
  simData <- data.frame(t, d, x, xsq, z)
  meth <- c("", "", "norm", "x^2", "")
  smf <- "Surv(t, d)~x+xsq+z+gamma1(xsq)"

  # x (column 3) should be flagged for Metropolis-Hastings
  setup <- smcfcs:::smcfcs.setup(simData, "flexsurv", smf, meth, verbose = FALSE,
                                 k = 0, imputeTimes = FALSE, originalKnots = TRUE)
  expect_equal(setup$mhVars, 3L)

  expect_error(
    imps <- smcfcs.flexsurv(simData, smformula = smf, method = meth,
                            k = 0, m = 2, numit = 5),
    NA
  )
  expect_true(all(sapply(imps$impDatasets, function(dat) !any(is.na(dat$x)))))
})

test_that("Flexsurv imputation of normal covariate with time-varying effect (MH) and censored times runs", {
  skip_on_cran()
  set.seed(1234)
  n <- 500
  z <- rnorm(n)
  x <- 0.5 * z + rnorm(n, sd = 0.5)
  shape <- 2 + 0.5 * x
  t <- (-log(runif(n)) / exp(x + z))^(1 / shape)
  d <- 1 * (t < 1)
  t[d == 0] <- 1
  x[runif(n) < 0.5] <- NA
  simData <- data.frame(t, d, x, z)

  expect_error(
    imps <- smcfcs.flexsurv(simData,
                            smformula = "Surv(t, d)~x+z+gamma1(x)",
                            method = c("", "", "norm", ""),
                            k = 0, imputeTimes = TRUE, m = 2, numit = 5
    ),
    NA
  )
  for (dat in imps$impDatasets) {
    # all covariate values and event times imputed
    expect_false(any(is.na(dat$x)))
    expect_true(all(dat$d == 1))
    # imputed times for originally censored individuals are beyond their censoring time
    expect_true(all(dat$t[simData$d == 0] >= simData$t[simData$d == 0]))
  }
})

test_that("Flexsurv with k=0 refits the outcome model each iteration (no fit failures)", {
  skip_on_cran()
  set.seed(1234)
  n <- 500
  z <- rnorm(n)
  x <- z + rnorm(n)
  t <- -log(runif(n)) / (1 * exp(x + z))
  d <- 1 * (t < 1)
  t[d == 0] <- 1
  x[runif(n) < 0.5] <- NA
  simData <- data.frame(t, d, x, z)

  # collect warnings rather than letting them propagate
  runAndCollectWarnings <- function(...) {
    warns <- character(0)
    withCallingHandlers(
      smcfcs.flexsurv(simData, smformula = "Surv(t, d)~x+z",
                      method = c("", "", "norm", ""),
                      k = 0, m = 2, numit = 5, ...),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    warns
  }

  # covariate imputation only
  expect_false(any(grepl("Flexsurv fit failed", runAndCollectWarnings())))
  # also imputing censored times
  expect_false(any(grepl("Flexsurv fit failed", runAndCollectWarnings(imputeTimes = TRUE))))
})
