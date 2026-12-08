# Published-study transcription and conversion checks.

# `.sa_model` asserts WT's exponent and estimates `bsex`; `.sa_fitwt` ESTIMATES
# the exponent, so WT is conditional for it. The pair is what separates "reads a
# covariate" from "estimated a coefficient for one", which is the rule
# conditioning is derived by, so both belong at file scope rather than being
# retyped inside the tests that need the contrast.
.sa_fitwt <- function() {
  ini({ tcl <- log(5); tv <- log(50); bwt <- 0.75
        eta.cl ~ 0.09; add.err <- 0.08 })
  model({ cl <- exp(tcl + eta.cl) * (WT/70)^bwt
          v <- exp(tv); cp <- linCmt(); cp ~ add(add.err) })
}

.sa_model <- function() {
  ini({ tcl <- log(5); tv <- log(50); bsex <- 0.15
        eta.cl ~ 0.09; add.err <- 0.08 })
  model({ cl <- exp(tcl + eta.cl) * (WT/70)^0.75 * exp(bsex * SEX)
          v  <- exp(tv) * (WT/70); cp <- linCmt(); cp ~ add(add.err) })
}

test_that("admPopulation reads a baseline table in the forms papers print", {
  skip_if_not_installed("randtoolbox")
  X <- covDraw(admPopulation(WT = c(mean = 75, sd = 16)), n = 40000L)
  expect_equal(mean(X[, "WT"]), 75, tolerance = 0.01)
  expect_equal(stats::sd(X[, "WT"]), 16, tolerance = 0.02)
  # a cv is a percent, as printed
  X <- covDraw(admPopulation(WT = c(mean = 75, cv = 20)), n = 40000L)
  expect_equal(stats::sd(X[, "WT"]), 15, tolerance = 0.02)
  # median + IQR, consistent with the lognormal, reproduces the quartiles
  X <- covDraw(admPopulation(CRCL = c(median = 92, iqr = c(70, 121))), n = 40000L)
  expect_equal(unname(stats::quantile(X[, "CRCL"], c(.25, .5, .75))),
               c(70, 92, 121), tolerance = 0.01)
  # a binary covariate is a proportion
  X <- covDraw(admPopulation(SEX = c(male = 0.55)), n = 20000L)
  expect_equal(mean(X[, "SEX"] == 1), 0.55, tolerance = 0.02)
})

test_that("a median and IQR inconsistent with the shape is SAID, not swallowed", {
  # Inconsistent median/IQR inputs must be reported.
  expect_message(admPopulation(CRCL = c(median = 92, iqr = c(62, 118))),
                 "not consistent")
  expect_silent(admPopulation(CRCL = c(median = 92, iqr = c(70, 121))))
  # a min-max is a rule of thumb, and says so
  expect_message(admPopulation(WT = c(median = 75, range = c(45, 110))),
                 "rule of thumb")
})

test_that("cor names PAIRS, so an independent covariate needs no padding", {
  skip_if_not_installed("randtoolbox")
  p <- admPopulation(WT = c(mean = 75, sd = 16), CRCL = c(mean = 92, sd = 24),
                     SEX = c(male = 0.55), cor = c(WT.CRCL = 0.45))
  X <- covDraw(p, n = 40000L)
  expect_equal(stats::cor(log(X[, "WT"]), log(X[, "CRCL"])), 0.45,
               tolerance = 0.02)
  expect_equal(stats::cor(X[, "WT"], X[, "SEX"]), 0, tolerance = 0.02)
  expect_error(admPopulation(WT = c(mean = 75, sd = 16),
                             CRCL = c(mean = 92, sd = 24), cor = c(WT = 0.4)),
               "does not name two")
  expect_error(admPopulation(WT = c(mean = 75, sd = 16),
                             CRCL = c(mean = 92, sd = 24),
                             cor = c(WT.CRCL = 0.2, CRCL.WT = 0.8)),
               "same covariate pair")
  # Discrete margins cannot use the continuous latent correlation model.
  expect_error(admPopulation(WT = c(mean = 75, sd = 16), SEX = c(male = 0.55),
                             cor = c(WT.SEX = 0.3)), "DISCRETE")
})

test_that("the paper's estimates go INTO the model, not into globals", {
  skip_if_not_installed("rxode2")
  s <- admStudy(model = .sa_model, est = c(tcl = log(7.5), bsex = 0.22),
                n = 100, dose = 200, times = c(1, 4), label = "s")
  expect_equal(s$ui$iniDf$est[s$ui$iniDf$name == "tcl"], log(7.5),
               tolerance = 1e-12)
  expect_equal(s$ui$iniDf$est[s$ui$iniDf$name == "bsex"], 0.22)
  # untouched parameters keep the model's own value
  expect_equal(s$ui$iniDf$est[s$ui$iniDf$name == "tv"], log(50))
  expect_error(admStudy(model = .sa_model, est = c(nope = 1), n = 10,
                        dose = 1, times = 1), "does not declare")
  expect_error(admStudy(model = .sa_model, est = c(tcl = 1, tcl = 2), n = 10,
                        dose = 1, times = 1), "must be unique")
  expect_error(admStudy(model = .sa_model, est = c(tcl = Inf), n = 10,
                        dose = 1, times = 1), "finite numeric")

  ui <- suppressMessages(rxode2::rxode2(.sa_model))
  original <- ui$iniDf$est[ui$iniDf$name == "tcl"]
  a <- admStudy(model = ui, est = c(tcl = log(6)), n = 10,
                dose = 1, times = 1)
  b <- admStudy(model = ui, est = c(tcl = log(7)), n = 10,
                dose = 1, times = 1)
  expect_equal(ui$iniDf$est[ui$iniDf$name == "tcl"], original)
  expect_equal(a$ui$iniDf$est[a$ui$iniDf$name == "tcl"], log(6))
  expect_equal(b$ui$iniDf$est[b$ui$iniDf$name == "tcl"], log(7))
})

test_that("a study is one currency or the other, and says which", {
  skip_if_not_installed("rxode2")
  expect_error(admStudy(model = .sa_model, E = 1:3, n = 10, dose = 1,
                        times = 1:3), "BOTH")
  expect_error(admStudy(model = .sa_model, V = 1, n = 10, dose = 1,
                        times = 1), "BOTH")
  expect_error(admStudy(E = 1, sd = 1, est = c(tcl = 1), n = 10, dose = 1,
                        times = 1), "cannot have `est`")
  expect_error(admStudy(n = 10, dose = 1, times = 1:3), "either a .model.")
  expect_error(admStudy(E = 1:3, n = 10, dose = 1, times = 1:3), "spread")
  expect_error(admStudy(E = 1:3, sd = 1:3, dose = 1, times = 1:3), "positive .n.")
  expect_error(admStudy(E = 1:2, sd = 1:2, n = 5, dose = 1, times = 1:3),
               "2 values but .times. has 3")
})

test_that("a SEM is scaled back to a per-subject spread by sqrt(n)", {
  # V is per-subject, so SEM covariance is multiplied by n.
  s <- admStudy(E = c(9, 7, 5), sem = c(0.2, 0.15, 0.1), n = 100, dose = 200,
                times = c(1, 4, 12), label = "s")
  expect_equal(sqrt(s$V), c(0.2, 0.15, 0.1) * 10, tolerance = 1e-12)
  expect_error(admStudy(E = c(9, 7), sd = c(1, 1), sem = c(1, 1), n = 10,
                        dose = 1, times = c(1, 2)), "both")
  expect_error(admStudy(E = c(9, 7), sd = c(-1, 1), n = 10,
                        dose = 1, times = c(1, 2)), "non-negative")
  expect_error(admStudy(E = c(9, 7), sem = c(1, Inf), n = 10,
                        dose = 1, times = c(1, 2)), "finite")
})

test_that("admStudies names studies from the objects they were built as", {
  skip_if_not_installed("rxode2")
  a <- admStudy(E = 1:3, sd = 1:3, n = 10, dose = 1, times = 1:3)
  b <- admStudy(E = 1:3, sd = 1:3, n = 20, dose = 1, times = 1:3)
  expect_named(admStudies(a, b), c("a", "b"))
  expect_named(admStudies(first = a, b), c("first", "b"))
  expect_error(admStudies(a, list(1)), "not one")
  expect_error(admStudies(x = a, x = b), "unique")
})

test_that("materialising a spec is deferred, and matches datagen directly", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  # Materialisation must match the equivalent datagen() call.
  s <- admStudy(model = .sa_model, est = c(tcl = log(5.2)),
                n = 240, dose = 200, times = c(1, 4, 12),
                population = admPopulation(WT = c(mean = 75, sd = 16),
                                           SEX = c(male = 0.55)),
                label = "s")
  got <- suppressWarnings(suppressMessages(
    admixr2:::.admMaterialise(admStudies(s))))
  ui <- suppressMessages(rxode2::rxode2(.sa_model))
  d <- ui$iniDf; d$est[d$name == "tcl"] <- log(5.2); ui$iniDf <- d
  # The same call written out by hand, conditioned the way the derivation does:
  # `.sa_model` estimates the SEX coefficient and asserts the weight exponent.
  # BOTH SIDES MUST NAME THE SAME STRATA. Compared on `$s` alone this passed
  # while both sides were NULL -- materialise conditional, datagen conditional too, and
  # neither had a study called `s` to compare.
  want <- suppressWarnings(suppressMessages(datagen(
    list(s = list(times = c(1, 4, 12), ev = rxode2::et(amt = 200), n = 240,
                  stratify = "SEX",
                  cov_dist = admPopulation(WT = c(mean = 75, sd = 16),
                                           SEX = c(male = 0.55)))),
    model = ui, control = datagenControl(method = "gh"))))
  expect_setequal(names(got), names(want))
  expect_setequal(names(got), c("s_s1", "s_s2"))
  for (k in names(want)) {
    expect_equal(got[[k]]$E, want[[k]]$E, tolerance = 1e-10)
    expect_equal(got[[k]]$V, want[[k]]$V, tolerance = 1e-10)
    expect_equal(got[[k]]$n, want[[k]]$n, tolerance = 1e-10)
  }
})

test_that("`by` expands into one study per level, splitting n by the proportion", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  # Reported subgroups become ordinary pinned studies.
  s <- admStudy(model = .sa_model, n = 200, dose = 200, times = c(1, 4, 12),
                population = admPopulation(WT = c(mean = 75, sd = 16),
                                           SEX = c(male = 0.6)),
                by = "SEX", label = "trial")
  got <- admixr2:::.admMaterialise(admStudies(s))
  # `.sa_model` asserts the weight exponent and estimates only the SEX
  # coefficient, which `by` has already pinned one level per study -- so there
  # is nothing left to condition on and each level is one study. What `by` is
  # responsible for is the LEVELS and the n split, and the sums below hold
  # however many strata each level is cut into.
  sx <- vapply(got, function(g) g[["cov"]][["SEX"]], 0)
  expect_setequal(unique(sx), c(0, 1))
  expect_equal(sum(vapply(got, function(g) g$n, 0)), 200)
  # 60% male -> the SEX = 1 level carries 120 subjects across its strata
  expect_equal(sum(vapply(got[sx == 1], function(g) g$n, 0)), 120)
  expect_equal(sum(vapply(got[sx == 0], function(g) g$n, 0)), 80)
  # and SEX is no longer marginalised inside any of them
  expect_false(any(vapply(got, function(g)
    "SEX" %in% admixr2:::.admCovSpecNames(g$cov_dist), logical(1))))
})

test_that("materialising a subgroup refuses a colliding study name", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  # A model reading ONLY the `by` covariate, so the levels are the whole
  # expansion and the names are exactly `trial_SEX0`/`trial_SEX1` -- a model
  # estimating a second covariate's coefficient would cut each level further
  # and give the names a stratum suffix this test is not about.
  sexonly <- function() {
    ini({ tcl <- log(5); tv <- log(50); bsex <- 0.2
          add.err <- 0.1; eta.cl ~ 0.09 })
    model({ cl <- exp(tcl + eta.cl) * exp(bsex * SEX)
            v  <- exp(tv); cp <- linCmt(); cp ~ add(add.err) })
  }
  s <- admStudy(model = sexonly, n = 200, dose = 200, times = c(1, 4, 12),
                population = admPopulation(SEX = c(male = 0.6)),
                by = "SEX", label = "trial")
  other <- list(E = 1, V = 1, n = 10, times = 1, ev = rxode2::et(amt = 1))
  expect_error(admixr2:::.admMaterialise(list(trial_SEX0 = other, trial = s)),
               "duplicate name 'trial_SEX0'")
})

test_that("a model source withdraws the standard error, explicit or not", {
  skip_if_not_installed("rxode2")
  src <- admStudy(model = .sa_model, n = 60, dose = 100, times = c(1, 4, 12),
                  population = admPopulation(WT = c(mean = 75, sd = 16),
                                             SEX = c(male = 0.5)))
  dat <- admStudy(E = c(1.6, 0.9, 0.3), sd = c(.4, .25, .1), n = 48,
                  dose = 100, times = c(1, 4, 12))
  # The model, not its uncertainty fields, marks a model source.
  expect_true(admixr2:::.admHasModelSource(admStudies(a = src, b = dat)))
  expect_false(admixr2:::.admHasModelSource(admStudies(b = dat)))

  st <- admStudies(a = src, b = dat)
  expect_equal(suppressMessages(
    admixr2:::.admResolveCovMethod("r", st, FALSE)), "none")
  # Explicit covariance methods are refused for model sources.
  expect_error(admixr2:::.admResolveCovMethod("r", st, TRUE), "model-implied")
  expect_error(admixr2:::.admResolveCovMethod("r,s", st, TRUE), "model-implied")
  # "none" is what the refusal asks for, so it passes through either way
  expect_equal(admixr2:::.admResolveCovMethod("none", st, TRUE), "none")
  expect_equal(admixr2:::.admResolveCovMethod("none", st, FALSE), "none")
  # and a fit with no model source is untouched
  expect_equal(admixr2:::.admResolveCovMethod("r", admStudies(b = dat), FALSE), "r")
  expect_equal(admixr2:::.admResolveCovMethod("r,s", admStudies(b = dat), TRUE),
               "r,s")
  # it reaches the control objects, which is where a fit reads it
  expect_equal(suppressMessages(adghControl(studies = st))$covMethod, "none")
  expect_error(adghControl(studies = st, covMethod = "r"), "model-implied")
})

test_that("model-source provenance is recursive through observations", {
  nested <- list(pub = list(observations = list(
    cp = list(E = 1, V = 1, n = 20, times = 1, .adm_src = TRUE))))
  expect_true(admixr2:::.admHasModelSource(nested))
  expect_error(admixr2:::.admResolveCovMethod("r", nested, TRUE),
               "model-implied")
})

.sa_cohort <- function(n = 6000L, rho = 0.5, p_male = 0.42, seed = 7L) {
  set.seed(seed)
  z1 <- stats::rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * stats::rnorm(n)
  data.frame(WT   = exp(log(78) + 0.20 * z1),
             CRCL = exp(log(85) + 0.35 * z2),
             SEX  = stats::rbinom(n, 1L, p_male))
}

test_that("admPopulation(data=) reproduces the hand-written table", {
  skip_if_not_installed("randtoolbox")
  coh <- .sa_cohort()
  # The copula uses latent-scale correlation.
  byhand <- covDist(
    WT   = list(meanlog = mean(log(coh$WT)),   sdlog = stats::sd(log(coh$WT))),
    CRCL = list(meanlog = mean(log(coh$CRCL)), sdlog = stats::sd(log(coh$CRCL))),
    SEX  = list(values = c(0, 1),
                probs  = c(1 - mean(coh$SEX), mean(coh$SEX))),
    cor  = matrix(c(1, stats::cor(log(coh$WT), log(coh$CRCL)), 0,
                    stats::cor(log(coh$WT), log(coh$CRCL)), 1, 0,
                    0, 0, 1), 3L, byrow = TRUE,
                  dimnames = list(c("WT", "CRCL", "SEX"),
                                  c("WT", "CRCL", "SEX"))))
  X <- covDraw(admPopulation(data = coh), n = 60000L)
  Y <- covDraw(byhand,                    n = 60000L)
  # margins match the COHORT on the natural scale, which is the contract the
  # typed-out form has too
  expect_equal(mean(X[, "WT"]),   mean(coh$WT),   tolerance = 0.01)
  expect_equal(stats::sd(X[, "WT"]), stats::sd(coh$WT), tolerance = 0.02)
  expect_equal(mean(X[, "SEX"]),  mean(coh$SEX),  tolerance = 0.02)
  expect_equal(stats::cor(log(X[, "WT"]), log(X[, "CRCL"])),
               stats::cor(log(Y[, "WT"]), log(Y[, "CRCL"])), tolerance = 0.02)
})

test_that("data-derived dependence follows overridden margin definitions", {
  set.seed(42)
  z <- stats::rnorm(5000)
  d <- data.frame(WT = 75 + 10 * z,
                  CRCL = exp(4 + .2 * (.8 * z + .6 * stats::rnorm(5000))))

  p <- admPopulation(data = d, dist = "normal",
                     CRCL = c(meanlog = mean(log(d$CRCL)),
                              sdlog = stats::sd(log(d$CRCL))))
  expect_equal(p[["latentR"]][1L, 2L], stats::cor(d$WT, log(d$CRCL)),
               tolerance = 1e-12)

  p <- admPopulation(data = d, dist = "normal",
                     WT = c(mean = mean(d$WT), sd = stats::sd(d$WT)),
                     CRCL = c(mean = mean(d$CRCL), sd = stats::sd(d$CRCL)))
  expect_equal(p[["latentR"]][1L, 2L], stats::cor(d$WT, d$CRCL),
               tolerance = 1e-12)
})

test_that("character binary columns report dependence that is dropped", {
  z <- seq(-3, 3, length.out = 500)
  d <- data.frame(WT = exp(4 + .2 * z),
                  SEX = ifelse(z > 0, "male", "female"))
  expect_message(admPopulation(data = d), "DROPPED")
})

test_that("overriding a cohort margin keeps its data-derived correlations", {
  skip_if_not_installed("randtoolbox")
  coh <- .sa_cohort()
  p <- admPopulation(data = coh,
                     WT = c(mean = mean(coh$WT), sd = stats::sd(coh$WT)))
  X <- covDraw(p, n = 40000L)
  expect_equal(stats::cor(log(X[, "WT"]), log(X[, "CRCL"])),
               stats::cor(log(coh$WT), log(coh$CRCL)), tolerance = 0.02)
})

test_that("at cannot silently compete with a population margin", {
  p <- admPopulation(SEX = c(male = 0.6))
  expect_error(admStudy(E = 1, sd = 1, n = 20, dose = 1, times = 1,
                        population = p, at = list(SEX = 1)),
               "also gives it a distribution")
})

test_that("at requires named finite scalar values", {
  args <- list(E = 1, sd = 1, n = 20, dose = 1, times = 1)
  expect_error(do.call(admStudy, c(args, list(at = list(1)))),
               "unique, non-empty covariate names")
  expect_error(do.call(admStudy, c(args, list(at = list(SEX = c(0, 1))))),
               "one finite number")
  expect_error(do.call(admStudy, c(args, list(at = list(SEX = Inf)))),
               "one finite number")
})

test_that("digitised profiles refuse source-only expansion arguments", {
  args <- list(E = 1, sd = 1, n = 20, dose = 1, times = 1,
               population = admPopulation(SEX = c(male = 0.6)))
  expect_error(do.call(admStudy, c(args, list(by = "SEX"))), "digitised data")
  # `stratify` is not an argument at all any more -- conditioning is derived from
  # the source's model, and digitised data has none to derive from.
  expect_error(do.call(admStudy, c(args, list(stratify = "SEX"))),
               "unused argument")
})

test_that("a stated margin beats the data, and a dropped association is said", {
  skip_if_not_installed("randtoolbox")
  coh <- .sa_cohort()
  p <- admPopulation(SEX = c(male = 0.60), data = coh)
  expect_equal(mean(covDraw(p, n = 40000L)[, "SEX"]), 0.60, tolerance = 0.02)
  # a stated correlation is not silently replaced by the sample one either
  p2 <- admPopulation(data = coh, cor = c(WT.CRCL = 0.05))
  X  <- covDraw(p2, n = 60000L)
  expect_equal(stats::cor(log(X[, "WT"]), log(X[, "CRCL"])), 0.05,
               tolerance = 0.02)
  # A pair is unordered, so reversing its spelling must still override the
  # data-derived WT.CRCL entry rather than leaving both entries to be applied.
  p3 <- admPopulation(data = coh, cor = c(CRCL.WT = 0.05))
  X  <- covDraw(p3, n = 60000L)
  expect_equal(stats::cor(log(X[, "WT"]), log(X[, "CRCL"])), 0.05,
               tolerance = 0.02)
  # Unsupported discrete-continuous dependence is reported when dropped.
  coh2 <- coh; coh2$SEX <- as.integer(coh$WT > stats::median(coh$WT))
  expect_message(admPopulation(data = coh2), "being DROPPED")
  expect_silent(invisible(admPopulation(data = coh)))
})

test_that("conditioning is derived from the model with nothing declared", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  # NOTHING IS SET. Whether a covariate is conditional or marginal is a
  # property of the source's own model, so admixr2 derives it -- and it has to
  # work off the parsed rxUi admStudy() stores rather than the original
  # function.
  s <- admStudy(model = .sa_model, n = 200, dose = 200, times = c(1, 4, 12),
                population = admPopulation(WT = c(mean = 75, sd = 16),
                                           SEX = c(male = 0.55)),
                label = "trial")
  got <- suppressWarnings(suppressMessages(
    admixr2:::.admMaterialise(admStudies(s))))
  # .sa_model estimates bsex and reads WT/SEX, so SEX is conditional and WT is not:
  # a fixed allometric exponent carries no fitted effect to recover.
  expect_gt(length(got), 1L)
  expect_true(all(vapply(got, function(g) !is.null(g[["cov"]][["SEX"]]),
                         logical(1))))
  expect_equal(sum(vapply(got, function(g) g$n, 0)), 200)
})

test_that("`by` names one declared discrete population margin", {
  pop <- admPopulation(SEX = c(male = 0.6), WT = c(mean = 75, sd = 16))
  args <- list(model = .sa_model, n = 20, dose = 1, times = 1,
               population = pop)
  expect_error(do.call(admStudy, c(args, list(by = TRUE))), "one non-empty")
  expect_error(do.call(admStudy, c(args, list(by = c("SEX", "WT")))),
               "one non-empty")
  expect_error(do.call(admStudy, c(args, list(by = "CRCL"))), "does not declare")
  expect_error(do.call(admStudy, c(args, list(by = "WT"))), "discrete")
})

test_that("a cohort data frame IS a population, and n comes from it", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  coh <- .sa_cohort(n = 300L)
  coh$ID <- seq_len(nrow(coh))          # a real cohort carries data columns too
  s <- suppressMessages(
    admStudy(model = .sa_model, population = coh, dose = 200,
             times = c(1, 4, 12), label = "trial"))
  expect_equal(s$n, 300)
  # Keep covariates absent from the source model for cross-study inference.
  expect_setequal(admixr2:::.admCovSpecNames(s$population),
                  c("WT", "CRCL", "SEX"))
  # ...but a reserved data column is never a covariate
  expect_false("ID" %in% admixr2:::.admCovSpecNames(s$population))
  expect_message(admStudy(model = .sa_model, population = coh, dose = 200,
                          times = c(1, 4, 12)), "'ID' is a data column")
  # an explicit n still wins
  s2 <- suppressMessages(
    admStudy(model = .sa_model, population = coh, n = 120, dose = 200,
             times = c(1, 4, 12)))
  expect_equal(s2$n, 120)
})

test_that("print.admStudies flags a covariate no source can identify", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  # Report covariates marginalised identically across all studies.
  coh <- .sa_cohort(n = 300L)
  s <- suppressMessages(
    admStudy(model = .sa_model, population = coh, dose = 200,
             times = c(1, 4, 12), label = "a"))
  out <- paste(utils::capture.output(print(admStudies(a = s))), collapse = " ")
  # `.sa_model` ESTIMATES the SEX coefficient, so the source carries
  # within-study information on SEX. WT is read at a fixed exponent, and CRCL
  # is declared by the cohort and never mentioned by the model: both are
  # integrated over, for the two different reasons print() distinguishes, and
  # neither is identified by any source here.
  expect_match(out, "SEX +within")
  expect_match(out, "WT +between")
  expect_match(out, "CRCL +between")
  expect_match(out, "informed by between-study information only")
  # the old working names are gone from the printout
  expect_no_match(out, "conditional|marginal")
  # that a published model carries no standard error is the other silent one:
  # said at transcription time, where the user can still change the design
  bare <- suppressMessages(
    admStudy(model = .sa_model, population = coh, dose = 200,
             times = c(1, 4, 12), label = "b"))
  out2 <- paste(utils::capture.output(print(admStudies(b = bare))),
                collapse = " ")
  expect_match(out2, "No standard error is reported")
})

test_that("a covariate constant within a study is pinned, not described", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  # Reject constant cohort columns at ingestion.
  coh <- .sa_cohort(n = 200L)
  coh$CRCL <- 62                       # one renal value for the whole study
  expect_error(
    suppressMessages(admStudy(model = .sa_model, population = coh, dose = 200,
                              times = c(1, 4, 12))),
    "is CONSTANT at 62")
  expect_error(
    suppressMessages(admStudy(model = .sa_model, population = coh, dose = 200,
                              times = c(1, 4, 12))),
    "at = list(CRCL = 62)", fixed = TRUE)
  # ...and the route it names actually works
  s <- suppressMessages(
    admStudy(model = .sa_model, population = coh[, c("WT", "SEX")],
             at = list(CRCL = 62), n = 200, dose = 200, times = c(1, 4, 12)))
  expect_equal(s$at$CRCL, 62)
  expect_false("CRCL" %in% admixr2:::.admCovSpecNames(s$population))
})

test_that("the derivation conditions on what the source model ESTIMATED", {
  skip_on_cran(); skip_if_not_installed("rxode2")
  # ESTIMATED, not merely read. `.sa_model` reads WT at a literal ^0.75 and SEX
  # at an estimated coefficient: the fixed exponent is an assumption, so that
  # source holds no evidence about weight and conditioning on it would buy strata
  # and no evidence. Marginal covers both that and a covariate the population
  # describes and the model never mentions.
  s <- suppressMessages(
    admStudy(model = .sa_model, n = 200, dose = 200, times = c(1, 4, 12),
             population = admPopulation(WT = c(mean = 75, sd = 16),
                                        SEX = c(male = 0.55)),
             label = "trial"))
  got <- suppressWarnings(suppressMessages(
    admixr2:::.admMaterialise(admStudies(s))))
  expect_setequal(unlist(lapply(got, function(g) names(g[["cov"]]))), "SEX")
  # WT is still described, and integrated over.
  expect_true(all(vapply(got, function(g)
    !is.null(g$cov_dist[["WT"]]) && !isTRUE(g$cov_dist[["WT"]][[".point"]]),
    logical(1))))
  expect_equal(sum(vapply(got, function(g) g$n, 0)), 200)
})

test_that("admStudy resolves v_denom from the currency the study is written in", {
  ev <- rxode2::et(amt = 100)
  tt <- c(1, 2, 4); EE <- c(2, 1.5, 1)

  # Published sd/sem values use the n-1 denominator.
  s_sd <- admStudy(E = EE, sd = c(.4, .3, .2), n = 60L, times = tt, ev = ev)
  expect_identical(s_sd$v_denom, "unbiased")
  s_sem <- admStudy(E = EE, sem = c(.4, .3, .2) / sqrt(60), n = 60L,
                    times = tt, ev = ev)
  expect_identical(s_sem$v_denom, "unbiased")

  # Supplied covariance matrices default to ML.
  s_V <- admStudy(E = EE, V = diag(c(.16, .09, .04)), n = 60L, times = tt, ev = ev)
  expect_identical(s_V$v_denom, "ml")

  # given both, the V is what is used, so the V's convention is what applies
  s_both <- admStudy(E = EE, V = diag(c(.16, .09, .04)), sd = c(.4, .3, .2),
                     n = 60L, times = tt, ev = ev)
  expect_identical(s_both$v_denom, "ml")

  # explicit always wins
  expect_identical(admStudy(E = EE, sd = c(.4, .3, .2), n = 60L, times = tt,
                            ev = ev, v_denom = "ml")$v_denom, "ml")
  expect_error(admStudy(E = EE, sd = c(.4, .3, .2), n = 60L, times = tt,
                        ev = ev, v_denom = "n-1"), "must be")
})

test_that("the resolved denominator reaches the conversion, and is shown", {
  ev <- rxode2::et(amt = 100)
  tt <- c(1, 2, 4)
  n  <- 60L
  sdv <- c(.4, .3, .2)
  s <- admStudy(E = c(2, 1.5, 1), sd = sdv, n = n, times = tt, ev = ev)

  # .admVDenom is what applies it: unbiased V scaled by (n-1)/n
  vv <- function(V) if (is.matrix(V)) diag(V) else as.numeric(V)
  got <- admixr2:::.admVDenom(unclass(s), "s")
  expect_equal(vv(got$V), sdv^2 * (n - 1) / n, tolerance = 1e-12)
  # ...and it is idempotent, so normalising twice cannot convert twice
  expect_identical(got$v_denom, "ml")
  expect_equal(vv(admixr2:::.admVDenom(got, "s")$V),
               sdv^2 * (n - 1) / n, tolerance = 1e-12)

  # Materialisation preserves the declared denominator.
  materialised <- admixr2:::.admMaterialise(admStudies(s))$s
  expect_identical(materialised$v_denom, "unbiased")
  expect_equal(vv(admixr2:::.admVDenom(materialised, "s")$V),
               sdv^2 * (n - 1) / n, tolerance = 1e-12)

  # the resolved convention is visible rather than silent
  expect_output(print(s), "unbiased denominator")
  expect_output(print(admStudy(E = c(2, 1.5, 1), V = diag(sdv^2), n = n,
                               times = tt, ev = ev)), "ml denominator")
})

test_that("a `by` level keeps the correlations among the margins it retains", {
  # Dropping a margin must rebuild positional latentR.
  cd <- suppressWarnings(covDist(
    SEX = list(values = c(0, 1), probs = c(.45, .55)),
    WT = c(mean = 75, sd = 16), CRCL = c(mean = 90, sd = 25),
    cor = matrix(c(1, 0, 0, 0, 1, .5, 0, .5, 1), 3L, 3L,
                 dimnames = list(c("SEX", "WT", "CRCL"),
                                 c("SEX", "WT", "CRCL")))))
  out <- admixr2:::.admCovDropMargin(cd, "SEX")
  expect_identical(admixr2:::.admCovSpecNames(out), c("WT", "CRCL"))
  R <- out[["latentR"]]
  expect_identical(dim(R), c(2L, 2L))
  expect_equal(R[1L, 2L], 0.5)
  # Dropping either member of a correlated pair would silently change the
  # retained population distribution.
  expect_error(admixr2:::.admCovDropMargin(cd, "CRCL"),
               "cannot materialise correlated 'CRCL' subgroups")
})

test_that("`population` does not accept a caller's own `joint` yet", {
  skip_if_not_installed("rxode2")
  # THE SECOND DOOR. covDist() refuses it, but `population` also takes a plain
  # list and the canon lets an existing sampler through untouched.
  raw <- list(WT  = list(quantile = function(u) stats::qlnorm(u, log(70), .25)),
              AGE = list(quantile = function(u) stats::qgamma(u, 9, 0.3)),
              joint = function(u) cbind(WT = stats::qlnorm(u[, 1], log(70), .25),
                                        AGE = stats::qgamma(u[, 2], 9, 0.3)))
  expect_error(admStudy(model = .sa_model, population = raw, n = 100,
                        dose = 200, times = c(1, 4)),
               "own `joint` sampler")
  # The sampler admixr2 BUILDS from `cor` arrives here on every correlated
  # population and must not be caught by that: `jointOwn` is the difference.
  expect_s3_class(
    admStudy(model = .sa_model, n = 100, dose = 200, times = c(1, 4),
             population = admPopulation(WT = c(mean = 75, sd = 16),
                                        CRCL = c(mean = 92, sd = 24),
                                        cor = c(WT.CRCL = 0.45))),
    "admStudy")
})

test_that("by refuses to discard an opaque joint sampler", {
  cd <- with_opaque_joint(
    suppressWarnings(covDist(SEX = list(values = c(0, 1), probs = c(.5, .5)),
            WT = c(mean = 75, sd = 16), CRCL = c(mean = 90, sd = 25))),
    function(u) cbind(SEX = as.integer(u[, 1] > .5),
                      WT = stats::qlnorm(u[, 2], log(75), .2),
                      CRCL = stats::qlnorm(u[, 2], log(90), .2)))
  expect_error(admixr2:::.admCovDropMargin(cd, "SEX"), "user-supplied `joint`")
})

test_that("a population is canonicalised on build, so `by` sees the same object", {
  # A plain list never went through the canon, so `cor` was still spelled `cor`
  # and .admCovDropMargin() -- which carries only `latentR` across -- dropped
  # the dependence without a word.
  raw <- list(WT = list(mean = 70, sd = 15, dist = "lnorm"),
              CRCL = list(mean = 90, sd = 22, dist = "lnorm"),
              SEX = list(values = c(0, 1), probs = c(.45, .55)),
              cor = matrix(c(1, .6, 0, .6, 1, 0, 0, 0, 1), 3L, 3L,
                           dimnames = rep(list(c("WT", "CRCL", "SEX")), 2L)))
  expect_equal(admixr2:::.admCovDropMargin(raw, "SEX")[["latentR"]][1L, 2L], 0.6)

  s <- admStudy(model = .sa_model, n = 100, dose = 200, times = c(1, 4),
                population = raw, by = "SEX", label = "s")
  expect_false(is.null(s$population[["latentR"]]))
  expect_null(s$population[["cor"]])
  expect_error(admStudy(model = .sa_model, n = 10, dose = 1, times = 1,
                        population = list(WT = list(mean = 70, sd = 15,
                                                    dist = "weibull"))),
               "not a valid covariate specification")
})

test_that("print() does not misreport a `by =` source", {
  skip_if_not_installed("rxode2")
  # `by` pins its covariate one level per study, so it is out of the
  # conditional set deliberately -- and subtracting that set alone then called
  # SEX "read at an asserted coefficient" for a model that estimates `bsex`,
  # under a "reported by SEX" line saying otherwise.
  pop <- admPopulation(WT = c(mean = 70, sd = 15), SEX = c(male = .55))
  out <- capture.output(print(admStudy(
    model = .sa_model, n = 200, dose = 200, times = c(1, 4),
    population = pop, by = "SEX")))
  expect_true(any(grepl("reported by SEX", out)))
  expect_false(any(grepl("within-study information on  nothing", out)))
  # WT genuinely IS asserted in `.sa_model` -- a fixed allometric exponent --
  # so that line stays; SEX must not be on it.
  .asserted <- grep("asserted coefficient", out, value = TRUE)
  expect_length(.asserted, 1L)
  expect_match(.asserted, "WT")
  expect_false(grepl("SEX", .asserted))
})

test_that("a `range` keyed by covariate names must be a list", {
  skip_if_not_installed("rxode2")
  # Read as the short form, `c(WT = 52, CRCL = 118)` attached both numbers to
  # whichever single covariate was conditional, as its low and high -- in the
  # fit and, once the plot was made to agree, in both.
  pop <- admPopulation(WT = c(mean = 70, sd = 15), CRCL = c(mean = 90, sd = 25))
  expect_error(suppressMessages(admixr2:::.admMaterialise(admStudies(
    s = admStudy(model = .sa_fitwt, population = pop, n = 100, dose = 200,
                 times = c(1, 4), subgroup = c(WT = 52, CRCL = 118))))),
    "is not a list")
  # `lo`/`hi` are not covariates, so the short form still stands.
  expect_silent(suppressMessages(admixr2:::.admMaterialise(admStudies(
    s = admStudy(model = .sa_fitwt, population = pop, n = 100, dose = 200,
                 times = c(1, 4), subgroup = c(lo = 52, hi = 118))))))
})

test_that("no enrolled-range warning for a DISCRETE conditional covariate", {
  skip_if_not_installed("rxode2")
  # A discrete margin is enumerated at its declared LEVELS, so a `range` buys
  # nothing and the warning's premise is false -- yet it fired for every source
  # estimating a discrete effect, asking for a span for a two-level factor.
  pop <- admPopulation(WT = c(mean = 70, sd = 15), SEX = c(male = .55))
  st  <- admStudies(s = admStudy(model = .sa_model, n = 100, dose = 200,
                                 times = c(1, 4), population = pop))
  w <- NULL
  withCallingHandlers(
    suppressMessages(admixr2:::.admMaterialise(st)),
    warning = function(z) { w <<- c(w, conditionMessage(z))
                            invokeRestart("muffleWarning") })
  expect_length(w, 0L)

  # A CONTINUOUS one with no range still warns, which is the case it is for.
  w2 <- NULL
  withCallingHandlers(
    suppressMessages(admixr2:::.admMaterialise(admStudies(
      s = admStudy(model = .sa_fitwt, n = 100, dose = 200, times = c(1, 4),
                   population = admPopulation(WT = c(mean = 70, sd = 15)))))),
    warning = function(z) { w2 <<- c(w2, conditionMessage(z))
                            invokeRestart("muffleWarning") })
  expect_length(w2, 1L)
  expect_match(w2, "FULL declared distribution")
})

test_that("conditioning is not a user option any more", {
  skip_if_not_installed("rxode2")
  pop <- admPopulation(WT = c(mean = 70, sd = 15), SEX = c(male = .55))
  # `stratify` is gone: whether a covariate is conditional or marginal follows
  # from whether the source's own model uses it.
  for (arg in list(list(stratify = TRUE), list(stratify = FALSE),
                   list(stratify = "SEX")))
    expect_error(
      do.call(admStudy, c(list(model = .sa_model, n = 100, dose = 200,
                               times = c(1, 4), population = pop), arg)),
      "unused argument")

  # ESTIMATED, not merely READ. `.sa_model` carries WT at a FIXED allometric
  # exponent and estimates `bsex`, so SEX is the only covariate it holds
  # evidence about: conditioning on WT would buy strata and no evidence, and credit
  # the source with information it never earned.
  sn <- admStudy(model = .sa_model, n = 100, dose = 200, times = c(1, 4),
                 population = pop, strata_nodes = 3L,
                 subgroup = list(WT = c(50, 100)), label = "s")
  g <- admixr2:::.admMaterialise(admStudies(s = sn))
  expect_identical(length(g), 2L)          # the 2 SEX levels, and no WT nodes

  # ESTIMATE the exponent and WT becomes conditional, at the caller's
  # precision: `strata_nodes` is the one knob that is not a statement about
  # which covariates are conditional.
  .fit_wt <- function() {
    ini({ tcl <- log(5); tv <- log(50); bsex <- 0.15; bwt <- 0.75
          eta.cl ~ 0.09; add.err <- 0.08 })
    model({ cl <- exp(tcl + eta.cl) * (WT/70)^bwt * exp(bsex * SEX)
            v  <- exp(tv) * (WT/70); cp <- linCmt(); cp ~ add(add.err) })
  }
  g2 <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .fit_wt, n = 100, dose = 200, times = c(1, 4),
    population = pop, strata_nodes = 3L,
    subgroup = list(WT = c(50, 100)), label = "s")))
  expect_identical(length(g2), 3L * 2L)    # 3 WT nodes x 2 SEX levels
  # THE NODES ARE THE CALLER'S, on every stratum: copied only inside the
  # "something was conditional" branch, a null fit took the default 9 while the full
  # fit took this 3, and a different resolution per study is what anova()
  # refuses to compare across.
  expect_true(all(vapply(g2, function(z) identical(z[[".adm_strata_nodes"]], 3L),
                         logical(1))))

  # And `range` reaches a MARGINAL covariate too. This model never mentions
  # CRCL, so CRCL is integrated over -- over the TRUNCATED margin, because the
  # enrolled span is true before admixr2 decides how to use the covariate.
  pop2 <- admPopulation(WT = c(mean = 70, sd = 15), SEX = c(male = .55),
                        CRCL = c(mean = 90, sd = 25))
  sp <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_model, n = 100, dose = 200, times = c(1, 4),
    population = pop2, strata_nodes = 1L,
    subgroup = list(CRCL = c(60, 120)), label = "s")))[[1L]]
  cr <- sp$cov_dist[["CRCL"]]
  expect_gte(admixr2:::.admCovQuantile(cr, 0.001), 60)
  expect_lte(admixr2:::.admCovQuantile(cr, 0.999), 120)

  # An unnamed `range` still needs exactly one conditional covariate to belong to,
  # and `.fit_wt` is conditional on two.
  expect_error(admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .fit_wt, n = 100, dose = 200, times = c(1, 4),
    population = pop, subgroup = c(50, 100), label = "s"))),
    "does not say which covariate")
  # With exactly one it is accepted, and belongs to that covariate -- SEX here,
  # whose only two levels the range keeps.
  g3 <- suppressMessages(admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_model, n = 100, dose = 200, times = c(1, 4),
    population = pop, subgroup = c(0, 1), label = "s"))))
  expect_identical(length(g3), 2L)

  # WHICH COVARIATE AN UNNAMED `range` BELONGS TO IS A QUESTION ABOUT THE
  # SOURCE, asked before the analysis model has any say. Resolved against the
  # NARROWED set instead, the same `studies` object worked under a model that
  # reads the covariate and died under the null that drops it -- which is the
  # nested pair this is all for.
  .one_cov <- admStudies(s = admStudy(
    model = .sa_model, n = 100, dose = 200, times = c(1, 4),
    population = pop, subgroup = c(0, 1), label = "s"))
  expect_identical(length(suppressMessages(
    admixr2:::.admMaterialise(.one_cov, analysis_covs = "SEX"))), 2L)
  # The null model reads no covariate: no nodes, and no error either.
  expect_identical(length(suppressMessages(
    admixr2:::.admMaterialise(.one_cov, analysis_covs = character(0)))), 1L)

  # ...and with TWO conditional covariates, narrowing to one used to make the
  # unnamed range unambiguous by accident and attach it to the survivor.
  expect_error(suppressMessages(admixr2:::.admMaterialise(
    admStudies(s = admStudy(model = .fit_wt, n = 100, dose = 200,
                            times = c(1, 4), population = pop,
                            subgroup = c(50, 100), label = "s")),
    analysis_covs = "WT")),
    "does not say which covariate")

  # And the derivation resolves to the covariates themselves, so a study
  # prints the set it found rather than a flag it was handed -- and says why
  # the one it did not is marginal, which is the part a reader cannot see
  # from the model.
  out <- capture.output(print(admStudy(model = .sa_model, n = 100, dose = 200,
                                       times = c(1, 4), population = pop,
                                       label = "s")))
  expect_match(paste(out, collapse = "\n"), "within-study information on +SEX")
  expect_match(paste(out, collapse = "\n"), "WT read at an asserted coefficient")
})

test_that("nodes are cut only along what the ANALYSIS model reads", {
  skip_if_not_installed("rxode2")
  # A source is conditional on what its OWN model estimated; which of those
  # admixr2 has to cut into nodes is narrowed to what the analysis model reads.
  # The narrowing is EXACT, not a saving with a cost: if a model's prediction
  # does not move across a source's nodes, the mixture those nodes collapse to
  # is a sufficient statistic for it. Measured at identical parameters, on a
  # source conditional on CRCL and WT with an analysis model reading WT only:
  #
  #   both conditional        50 studies   OFV -3041.72602426
  #   only WT conditional     10 studies   OFV -3041.72606427   diff -0.00004
  #   only CRCL conditional   10 studies   OFV -3115.32302414   diff -73.59700
  #
  # so collapsing the unread direction is free to four decimals and collapsing
  # a read one is not. Against a fully marginal reference the invariance is
  # -0.158 at 3 nodes, +0.00003 at 5 and -0.00000001 at 9 -- it is the
  # quadrature converging, not an approximation being tolerated.
  pop <- admPopulation(WT = c(mean = 70, sd = 15), SEX = c(male = .55))
  .src <- function() {
    ini({ tcl <- log(5); tv <- log(50); bsex <- 0.15; bwt <- 0.75
          eta.cl ~ 0.09; add.err <- 0.08 })
    model({ cl <- exp(tcl + eta.cl) * (WT/70)^bwt * exp(bsex * SEX)
            v  <- exp(tv); cp <- linCmt(); cp ~ add(add.err) })
  }
  st <- admStudies(s = admStudy(model = .src, n = 100, dose = 200,
                                times = c(1, 4), population = pop,
                                strata_nodes = 3L, label = "s"))
  # An analysis model reading both: 3 WT nodes x 2 SEX levels.
  g_both <- suppressWarnings(suppressMessages(
    admixr2:::.admMaterialise(st, analysis_covs = c("WT", "SEX"))))
  expect_identical(length(g_both), 3L * 2L)
  expect_true(all(vapply(g_both, function(z)
    isTRUE(z$cov_dist[["WT"]][[".point"]]), logical(1))))

  # Reading SEX only: the WT nodes collapse, the SEX levels stay, and WT is
  # integrated over the distribution the source declared.
  g_sex <- suppressWarnings(suppressMessages(
    admixr2:::.admMaterialise(st, analysis_covs = "SEX")))
  expect_identical(length(g_sex), 2L)
  expect_false(any(vapply(g_sex, function(z)
    isTRUE(z$cov_dist[["WT"]][[".point"]]), logical(1))))

  # Reading neither -- the null model of a nested pair -- leaves one study,
  # marginal over both, and `n` is conserved whichever way it is cut.
  g_none <- suppressWarnings(suppressMessages(
    admixr2:::.admMaterialise(st, analysis_covs = character(0))))
  expect_identical(length(g_none), 1L)
  for (g in list(g_both, g_sex, g_none))
    expect_equal(sum(vapply(g, function(z) z$n, 0)), 100)
})

test_that("admPopulation guards the data-frame route it advertises", {
  set.seed(4)
  d <- data.frame(WT = rlnorm(60, log(70), .2), CRCL = rlnorm(60, log(90), .25))
  # a discrete margin typed in for a covariate the listing does not report
  p <- admPopulation(SEX = c(male = .55), data = d)
  expect_setequal(admixr2:::.admCovSpecNames(p), c("SEX", "WT", "CRCL"))
  # NA is a hole in the margin, not a level -- sort() used to swallow it
  d2 <- d; d2$SEX <- factor(c(rep("m", 30), rep("f", 29), NA))
  expect_error(admPopulation(data = d2), "missing or non-finite")
  # a matrix `cor` is checked exactly as the named-vector form is
  M <- matrix(c(1, .5, .5, 1), 2L, 2L,
              dimnames = rep(list(c("WT", "SEX")), 2L))
  expect_error(admPopulation(WT = c(mean = 70, sd = 15), SEX = c(male = .55),
                             cor = M), "DISCRETE")
  # positional dimnames are not guessable once the data appends its own columns
  expect_error(suppressMessages(
    admPopulation(data = d, cor = matrix(c(1, .3, .3, 1), 2L, 2L))),
    "must have dimnames")
  expect_message(admPopulation(data = d,
                               cor = matrix(c(1, .3, .3, 1), 2L, 2L,
                                            dimnames = rep(list(c("WT", "CRCL")), 2L))),
                 "REPLACED rather than merged")
})

test_that("admPopulation refuses duplicate covariate names", {
  expect_error(admPopulation(WT = c(mean = 70, sd = 10),
                             WT = c(mean = 80, sd = 12)),
               "covariate names must be unique")
})

# -- dose rules: doseBands() for a dosing table, a function for mg/kg or a formula

# source model WITHOUT a CRCL coefficient, so the banded covariate stays
# marginal and the expansion is directly inspectable (no strata on top)
.sa_noccr <- function() {
  ini({ tcl <- log(5); tv <- log(50); add.err <- 0.08; eta.cl ~ 0.09 })
  model({ cl <- exp(tcl + eta.cl); v <- exp(tv)
          cp <- linCmt(); cp ~ add(add.err) })
}
.sa_bands <- doseBands(CRCL, breaks = 30, amt = c(100, 200))

test_that("doseBands() expands into one study per band, weighted and truncated", {
  skip_if_not_installed("rxode2")
  pop <- admPopulation(CRCL = c(mean = 60, sd = 25))
  s <- admStudy(model = .sa_noccr, population = pop,
                n = 100, times = c(1, 2, 4), dose = .sa_bands)
  m <- admixr2:::.admMaterialise(admixr2::admStudies(s = s))
  expect_setequal(names(m), c("s_CRCLb1", "s_CRCLb2"))
  # band probabilities from the declared margin: P(CRCL < 30)
  spec <- admixr2:::.admCovDistCanon(pop)$CRCL
  p1 <- stats::plnorm(30, spec$meanlog, spec$sdlog)
  expect_equal(m$s_CRCLb1$n, 100 * p1, tolerance = 1e-6)
  expect_equal(m$s_CRCLb2$n, 100 * (1 - p1), tolerance = 1e-6)
  # each band carries its own dose
  expect_equal(as.data.frame(m$s_CRCLb1$ev)$amt[1], 100)
  expect_equal(as.data.frame(m$s_CRCLb2$ev)$amt[1], 200)
  # each band's CRCL margin is truncated to the band
  q1 <- m$s_CRCLb1$cov_dist$CRCL$quantile(c(0.01, 0.5, 0.99))
  q2 <- m$s_CRCLb2$cov_dist$CRCL$quantile(c(0.01, 0.5, 0.99))
  expect_true(all(q1 <= 30) && all(q2 >= 30))
})

test_that("doseBands() conditions on the band when the banded covariate is correlated", {
  skip_if_not_installed("rxode2")
  # .sa_noccr fits no CRCL coefficient, so CRCL stays MARGINAL in the source.
  # Regression 1: admStudy() canonises `population`, so the band spec was
  # installed under a LIVE `joint` closure over the full margins and the canon
  # early-returned past the truncation. Regression 2: truncating a margin is
  # not conditioning on the band -- the correlated WT must shift within the
  # low-CRCL band, which needs the point-conditional at nodes inside the band.
  pop <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 60, sd = 25),
                       cor = c(WT.CRCL = 0.6))
  s <- admStudy(model = .sa_noccr, population = pop,
                n = 100, times = c(1, 2, 4), dose = .sa_bands,
                strata_nodes = 4L)
  m <- admixr2:::.admMaterialise(admixr2::admStudies(s = s))
  b1 <- grep("_CRCLb1", names(m), value = TRUE)
  b2 <- grep("_CRCLb2", names(m), value = TRUE)
  expect_length(b1, 4L); expect_length(b2, 4L)   # band x node expansion
  # band probabilities still split n
  spec <- admixr2:::.admCovDistCanon(pop)$CRCL
  p1 <- stats::plnorm(30, spec$meanlog, spec$sdlog)
  expect_equal(sum(vapply(m[b1], function(x) x$n, 0)), 100 * p1, tolerance = 1e-6)
  expect_equal(sum(vapply(m[b2], function(x) x$n, 0)), 100 * (1 - p1), tolerance = 1e-6)
  # every node's pinned CRCL sits inside its band, with the band's dose
  for (nm in b1) {
    expect_lte(m[[nm]]$cov$CRCL, 30 + 1e-8)
    expect_equal(as.data.frame(m[[nm]]$ev)$amt[1], 100)
  }
  for (nm in b2) {
    expect_gte(m[[nm]]$cov$CRCL, 30 - 1e-8)
    expect_equal(as.data.frame(m[[nm]]$ev)$amt[1], 200)
  }
  # the remaining correlated covariate is conditioned on the node: pooling
  # draws over each band's nodes reproduces E[WT | band] from the full law.
  # Conditioning on the band's OWN score instead of the full-margin latent
  # left WT nearly unshifted (76.5 against 58.7) -- a 30% tolerance hid it.
  wt_mean <- function(nms) sum(vapply(nms, function(nm) {
    X <- covDraw(admixr2:::.admCovDistCanon(m[[nm]]$cov_dist), n = 20000L)
    m[[nm]]$n * mean(X[, "WT"])
  }, 0)) / sum(vapply(m[nms], function(x) x$n, 0))
  X <- covDraw(admixr2:::.admCovDistCanon(pop), n = 200000L)
  expect_equal(wt_mean(b1), mean(X[X[, "CRCL"] < 30, "WT"]), tolerance = 0.01)
  expect_equal(wt_mean(b2), mean(X[X[, "CRCL"] >= 30, "WT"]), tolerance = 0.01)
})

test_that("doseBands() builds and checks the table", {
  b <- doseBands(CRCL, breaks = 30, amt = c(100, 200))
  expect_identical(b, doseBands("CRCL", 30, c(100, 200)))
  expect_identical(format(b), "CRCL < 30: 100; CRCL >= 30: 200")
  expect_identical(format(doseBands(WT, c(50, 80), c(1, 2, 3))),
                   "WT < 50: 1; 50 to < 80: 2; WT >= 80: 3")
  expect_error(doseBands(CRCL, c(60, 30), c(1, 2, 3)), "strictly increasing")
  expect_error(doseBands(CRCL, 30, c(1, 2, 3)), "one amount per band")
  expect_error(doseBands(CRCL, 30, c(1, -2)), "non-negative")
})

test_that("admStudy() validates the dose rule", {
  pop <- admPopulation(CRCL = c(mean = 60, sd = 25))
  st  <- function(...) admStudy(model = .sa_noccr, n = 10, times = 1:2, ...)
  expect_error(st(population = pop, dose = 100, ev = rxode2::et(amt = 1)),
               "both `dose` and `ev`")
  expect_error(st(population = pop, dose = "a lot"), "needs a `dose`")
  expect_error(st(population = pop, dose = c(1, 2)), "one finite non-negative")
  expect_error(st(population = pop, by = "CRCL", dose = .sa_bands),
               "doseBands\\(\\) and `by`")
  expect_error(admStudy(E = 1:2, sd = 0.1, n = 10, times = 1:2, dose = .sa_bands),
               "digitised data cannot")
  expect_error(st(population = admPopulation(WT = c(mean = 70, sd = 10)),
                  dose = .sa_bands), "does not declare")
  expect_error(st(population = admPopulation(SEX = c(male = .5)),
                  dose = doseBands(SEX, 0.5, c(1, 2))), "CONTINUOUS")
  expect_error(st(population = pop, at = list(CRCL = 50), dose = .sa_bands),
               "`at` pins")
  expect_error(st(population = pop, subgroup = list(CRCL = c(75, 15)),
                  dose = .sa_bands), "two increasing")
  # an open band on a QUANTILE-declared margin is accepted
  expect_s3_class(st(population = admPopulation(CRCL = list(quantile =
    function(u) stats::qweibull(u, 2, 60))), dose = .sa_bands), "admStudy")
  # the released `ev` spelling still works
  expect_s3_class(st(population = pop, ev = rxode2::et(amt = 100)), "admStudy")
})

test_that("admStudy() validates a dose function at the nodes it will use", {
  pop <- admPopulation(WT = c(mean = 75, sd = 16))
  st  <- function(...) admStudy(model = .sa_fitwt, n = 10, times = 1:2, ...)
  expect_error(st(population = pop, dose = function() 100), "reads no covariate")
  expect_error(st(population = pop, dose = function(...) 100), "named arguments")
  expect_error(st(population = pop, dose = function(CRCL) 2 * CRCL),
               "does not declare")
  expect_error(st(population = pop, at = list(WT = 70),
                  dose = function(WT) 2 * WT), "`at` pins")
  expect_error(st(population = pop, dose = function(WT) c(WT, WT)),
               "one amount or an")
  # a NORMAL weight's tail node sits below 0 kg: refused while writing it down
  popn <- suppressWarnings(admPopulation(WT = c(mean = 70, sd = 20),
                                         dist = "normal"))
  expect_error(st(population = popn, dose = function(WT) 2 * WT),
               "the dose function gives -")
  # ... unless the enrolled range keeps it positive
  expect_s3_class(st(population = popn, subgroup = list(WT = c(40, 110)),
                     dose = function(WT) 2 * WT), "admStudy")
  expect_error(admStudy(E = 1:2, sd = 0.1, n = 10, times = 1:2,
                        dose = function(WT) 2 * WT), "digitised data cannot")
})

test_that("dosing details are checked where they are written", {
  # rxode2::et() ignores names it does not know, so a typo must fail here
  expect_error(doseBands(CRCL, 30, c(1, 2), adl = 6), "not an rxode2::et")
  expect_error(doseBands(CRCL, 30, c(1, 2), 12), "must be named")
  expect_identical(format(doseBands(CRCL, 30, c(1, 2), ii = 12, addl = 6)),
                   "CRCL < 30: 1; CRCL >= 30: 2  (ii = 12, addl = 6)")
  pop <- admPopulation(WT = c(mean = 75, sd = 16))
  expect_error(admStudy(model = .sa_fitwt, population = pop, n = 10,
                        times = 1:2, dose = function(WT) "a lot"),
               "one amount or an")
  expect_error(admStudy(model = .sa_fitwt, population = pop, n = 10,
                        times = 1:2,
                        dose = function(WT) rxode2::et(amt = -WT)),
               "finite and non-negative")
})

test_that("doseBands() cuts the bands inside an enrolled `range`, without a warning", {
  skip_if_not_installed("rxode2")
  # the range used to be refused while the band path still triggered the
  # "no range given" warning it then could not satisfy
  pop <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 60, sd = 25),
                       cor = c(WT.CRCL = 0.6))
  s <- admStudy(model = .sa_noccr, population = pop, n = 100,
                times = c(1, 2, 4), dose = .sa_bands,
                subgroup = list(CRCL = c(15, 75)), strata_nodes = 4L)
  m <- expect_no_warning(admixr2:::.admMaterialise(admixr2::admStudies(s = s)))
  b1 <- grep("_CRCLb1", names(m), value = TRUE)
  b2 <- grep("_CRCLb2", names(m), value = TRUE)
  spec <- admixr2:::.admCovDistCanon(pop)$CRCL
  F <- function(x) stats::plnorm(x, spec$meanlog, spec$sdlog)
  p1 <- (F(30) - F(15)) / (F(75) - F(15))
  expect_equal(sum(vapply(m[b1], function(x) x$n, 0)), 100 * p1, tolerance = 1e-6)
  expect_equal(sum(vapply(m[b2], function(x) x$n, 0)), 100 * (1 - p1), tolerance = 1e-6)
  cr <- vapply(m, function(x) x$cov$CRCL, 0)
  expect_true(all(cr[b1] >= 15 & cr[b1] <= 30))
  expect_true(all(cr[b2] >= 30 & cr[b2] <= 75))
})

test_that("a dose function expands into per-node studies with amt = f(node)", {
  skip_if_not_installed("rxode2")
  pop <- admPopulation(WT = c(mean = 75, sd = 16))
  s <- admStudy(model = .sa_fitwt, population = pop,
                n = 90, times = c(1, 2, 4), strata_nodes = 5L,
                dose = function(WT) 2 * WT)
  m <- admixr2:::.admMaterialise(admixr2::admStudies(s = s))
  expect_length(m, 5L)
  expect_true(all(grepl("^s_WTm[1-5]$", names(m))))
  # n weights sum to n; each node's amt is 2 * its pinned WT
  expect_equal(sum(vapply(m, function(x) x$n, 0)), 90, tolerance = 1e-8)
  for (nm in names(m)) {
    amt <- as.data.frame(m[[nm]]$ev)$amt[1]
    expect_equal(amt, 2 * m[[nm]]$cov$WT, tolerance = 1e-8)
  }
  # nodes span the declared margin
  w <- vapply(m, function(x) x$cov$WT, 0)
  expect_true(min(w) < 75 && max(w) > 75)
})

test_that("a dose function keeps the WT node's conditioning through a second stratify pass", {
  skip_if_not_installed("rxode2")
  # the source also fits CRCL, so datagen stratifies each (already
  # WT-conditioned) node on CRCL. .admCovStrata ignored the incoming
  # latentMu/latentScale and re-cut CRCL from its UNCONDITIONAL law, which
  # erased the WT-CRCL dependence entirely.
  mod <- function() {
    ini({ tcl <- log(5); b <- 0.5; tv <- log(50); add.err <- 0.08; eta.cl ~ 0.09 })
    model({ cl <- exp(tcl + b * log(CRCL / 60) + eta.cl); v <- exp(tv)
            cp <- linCmt(); cp ~ add(add.err) })
  }
  pop <- admPopulation(CRCL = c(mean = 60, sd = 25), WT = c(mean = 75, sd = 15),
                       cor = c(WT.CRCL = 0.6))
  s <- admStudy(model = mod, population = pop, n = 100, times = c(1, 2, 4),
                dose = function(WT) 2 * WT)
  m <- suppressWarnings(admixr2:::.admMaterialise(admixr2::admStudies(s = s)))
  nn <- vapply(m, function(x) x$n, 0)
  xy <- cbind(vapply(m, function(x) x$cov$WT, 0),
              vapply(m, function(x) x$cov$CRCL, 0))
  X <- covDraw(admixr2:::.admCovDistCanon(pop), n = 200000L)
  expect_equal(sum(nn * xy[, 2]) / sum(nn), mean(X[, "CRCL"]), tolerance = 0.01)
  expect_equal(stats::cov.wt(xy, wt = nn / sum(nn), cor = TRUE)$cor[1, 2],
               stats::cor(X[, "WT"], X[, "CRCL"]), tolerance = 0.02)
})

test_that("every dose group gets the timing it was written with", {
  skip_if_not_installed("rxode2")
  ev1 <- function(x) as.data.frame(x$ev)
  # a table: et() details apply to every band
  m <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_noccr, population = admPopulation(CRCL = c(mean = 60, sd = 25)),
    n = 50, times = c(1, 2, 4),
    dose = doseBands(CRCL, 30, c(100, 200), ii = 12, addl = 2, dur = 1))))
  expect_equal(vapply(m, function(x) ev1(x)$amt[1], 0), c(100, 200),
               ignore_attr = TRUE)
  expect_true(all(vapply(m, function(x) ev1(x)$ii[1] == 12 &&
                    ev1(x)$addl[1] == 2 && ev1(x)$dur[1] == 1, logical(1))))
  # a function returning an et(), as for one subject in an nlmixr2 dataset:
  # a double loading dose, then the mg/kg maintenance dose
  f <- function(WT) rxode2::et(amt = 4 * WT) |>
    rxode2::et(amt = 2 * WT, time = 12, ii = 12, addl = 1)
  m <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_fitwt, population = admPopulation(WT = c(mean = 75, sd = 16)),
    n = 50, times = c(1, 2, 4), strata_nodes = 3L, dose = f)))
  for (x in m) {
    a <- ev1(x)$amt[ev1(x)$evid == 1]
    expect_equal(a, c(4, 2) * x$cov$WT, tolerance = 1e-10)
  }
})

test_that("a dose function of two covariates is cut over both", {
  skip_if_not_installed("rxode2")
  f <- function(WT, SEX) 2 * WT * (1 + 0.1 * SEX)
  s <- admStudy(model = .sa_fitwt, n = 100, times = c(1, 2, 4),
                strata_nodes = 3L, dose = f,
                population = admPopulation(WT = c(mean = 75, sd = 16),
                                           SEX = c(male = 0.4)))
  m <- admixr2:::.admMaterialise(admStudies(s = s))
  expect_length(m, 6L)                         # 3 WT nodes x 2 SEX levels
  expect_equal(sum(vapply(m, function(x) x$n, 0)), 100, tolerance = 1e-8)
  for (x in m)
    expect_equal(as.data.frame(x$ev)$amt[1], f(x$cov$WT, x$cov$SEX),
                 tolerance = 1e-10)
  # SEX's level probabilities are kept
  sx <- vapply(m, function(x) x$cov$SEX, 0); nn <- vapply(m, function(x) x$n, 0)
  expect_equal(sum(nn[sx == 1]) / 100, 0.4, tolerance = 1e-8)
})

test_that("print() shows the dose rule", {
  skip_if_not_installed("rxode2")
  pop <- admPopulation(WT = c(mean = 75, sd = 16), CRCL = c(mean = 60, sd = 25))
  expect_output(print(admStudy(model = .sa_noccr, population = pop, n = 10,
                               times = 1:2,
                               dose = doseBands(CRCL, 30, c(100, 200),
                                                ii = 12, addl = 6))),
                ">= 30 +0 +central \\(default\\) +200 +12 +6")
  expect_output(print(admStudy(model = .sa_fitwt, population = pop, n = 10,
                               times = 1:2, dose = function(WT) 2 * WT)),
                "dose = f\\(WT\\).*function\\(WT\\) 2 \\* WT")
})

test_that("a dose function with a `range` on its covariate materialises", {
  skip_if_not_installed("rxode2")
  # the range cut the nodes, then was re-applied to the POINT spec and died
  # in .admCovTruncSpec ("need at least two non-NA values to interpolate")
  s <- admStudy(model = .sa_fitwt, population = admPopulation(WT = c(mean = 75, sd = 16)),
                n = 90, times = c(1, 2, 4), strata_nodes = 5L,
                subgroup = list(WT = c(50, 110)), dose = function(WT) 2 * WT)
  m <- admixr2:::.admMaterialise(admixr2::admStudies(s = s))
  w <- vapply(m, function(x) x$cov$WT, 0)
  expect_true(all(w >= 50 & w <= 110))
  expect_equal(sum(vapply(m, function(x) x$n, 0)), 90, tolerance = 1e-8)
})

test_that(".admCovCdfOf inverts a quantile-function margin to the closed form", {
  spec <- list(quantile = function(u) stats::qlnorm(u, 4, 0.5))
  f <- admixr2:::.admCovCdfOf(spec)
  xs <- c(20, 50, 80, 150)
  expect_equal(f(xs), stats::plnorm(xs, 4, 0.5), tolerance = 1e-3)
  expect_identical(f(c(-Inf, Inf)), c(0, 1))
})

test_that(".admCovEffMargin folds a conditioned child's latent shift into its margin", {
  # readers (identifiability warning, plot centres) used the declared margin
  # and saw every conditioned child at the unconditional centre
  cd <- list(WT = list(meanlog = log(75), sdlog = 0.2),
             CRCL = list(meanlog = log(60), sdlog = 0.4),
             latentMu = c(0, 1), latentScale = c(1, 0.5))
  expect_identical(admixr2:::.admCovEffMargin(cd, "WT"), cd$WT)
  em <- admixr2:::.admCovEffMargin(cd, "CRCL")
  expect_equal(em$quantile(0.5), 60 * exp(0.4))
  expect_equal(em$quantile(stats::pnorm(1)), 60 * exp(0.4 * 1.5))
})

test_that("simulated = TRUE is scored as a sample: no model-source mark, SEs kept", {
  skip_if_not_installed("rxode2")
  pub <- admStudy(model = .sa_noccr, n = 100, dose = 100, times = c(1, 2, 4))
  sim <- admStudy(model = .sa_noccr, n = 100, dose = 100, times = c(1, 2, 4),
                  simulated = TRUE)
  expect_true(admixr2:::.admHasModelSource(admStudies(pub = pub)))
  expect_false(admixr2:::.admHasModelSource(admStudies(sim = sim)))
  # same numbers, only the published claim differs
  mp <- admixr2:::.admMaterialise(admStudies(pub = pub))$pub
  ms <- admixr2:::.admMaterialise(admStudies(sim = sim))$sim
  expect_true(isTRUE(mp$.adm_src))
  expect_null(ms$.adm_src)
  expect_equal(ms$E, mp$E); expect_equal(ms$V, mp$V)
  # covMethod is left alone for a simulated trial, forced to "none" otherwise
  expect_identical(admixr2:::.admResolveCovMethod("r,s",
                     admixr2:::.admMaterialise(admStudies(sim = sim)), FALSE), "r,s")
  expect_identical(suppressMessages(admixr2:::.admResolveCovMethod("r,s",
                     admStudies(pub = pub), FALSE)), "none")
  # the print says what it is
  expect_output(print(sim), "SIMULATED trial")
  expect_output(print(admStudies(pub = pub, sim = sim)), "1 simulated trial")
  # a simulated trial needs a model to simulate from
  expect_error(admStudy(E = c(1, 2), sd = c(.1, .2), n = 10, times = 1:2,
                        dose = 1, simulated = TRUE), "needs a `model`")
  expect_error(admStudy(model = .sa_noccr, n = 10, dose = 1, times = 1:2,
                        simulated = NA), "TRUE or FALSE")
})

test_that("datagen() shows what admStudy() objects imply", {
  skip_if_not_installed("rxode2")
  sim <- admStudy(model = .sa_noccr, n = 100, dose = 100, times = c(1, 2, 4),
                  simulated = TRUE)
  pub <- admStudy(model = .sa_noccr, n = 100, dose = 100, times = c(1, 2, 4))
  g <- datagen(admStudies(sim = sim, pub = pub))
  expect_setequal(names(g), c("sim", "pub"))
  expect_equal(g$sim$E, admixr2:::.admMaterialise(admStudies(sim = sim))$sim$E)
  expect_null(g$sim$.adm_src); expect_true(isTRUE(g$pub$.adm_src))
  expect_named(datagen(sim), "study")
  expect_error(datagen(admStudies(sim = sim), model = .sa_noccr), "not used")
})

test_that("review fixes: unnamed range, et rows, data.frame dose, doseBands name, datagen control", {
  popn <- suppressWarnings(admPopulation(WT = c(mean = 70, sd = 20),
                                         dist = "normal"))
  st <- function(...) admStudy(model = .sa_fitwt, n = 10, times = 1:2, ...)
  # an unnamed range bounds the one dosing covariate, as it does at materialise
  expect_s3_class(st(population = popn, subgroup = c(40, 110),
                     dose = function(WT) 2 * WT), "admStudy")
  # a reset / other-type row has amt = NA and is not a dose
  ev <- admixr2:::.admDoseEvAt(function(WT)
    rxode2::et(time = 0, evid = 3) |> rxode2::et(amt = 2 * WT, time = 1),
    list(WT = 70))
  expect_s3_class(ev, "rxEt")
  # a plain data.frame is not an event table
  expect_error(st(population = popn,
                  dose = data.frame(time = 0, amt = 100, evid = 1)), "needs a")
  # a variable holding the covariate name
  cv <- "CRCL"
  expect_identical(doseBands(cv, 30, c(100, 200))$covariate, "CRCL")
  expect_identical(doseBands(CRCL, 30, c(100, 200))$covariate, "CRCL")
  # datagen() refuses a control it would otherwise drop
  expect_error(datagen(admStudies(st(population = popn, subgroup = c(40, 110),
                 dose = 100)), control = datagenControl()), "`control` is not")
})

test_that("a kinked dose function warns; a smooth one does not; nodes are reused", {
  pop <- admPopulation(WT = c(mean = 75, sd = 16))
  st  <- function(...) admStudy(model = .sa_fitwt, n = 10, times = 1:2,
                                population = pop, ...)
  expect_warning(st(dose = function(WT) pmin(15 * WT, 1000)), "not smooth")
  expect_warning(st(dose = function(WT) 2 * WT), NA)
  expect_warning(st(dose = function(WT) WT^0.75), NA)
  s <- st(dose = function(WT) 2 * WT)
  expect_false(is.null(s[[".dose_strata"]]))
  g <- datagen(admStudies(s))
  expect_gt(length(g), 1L)
})

test_that("every et() argument can depend on covariates", {
  skip_if_not_installed("rxode2")
  ev1 <- function(x) as.data.frame(x$ev)
  # doseBands: length-1 shared, length-k per band
  m <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_noccr, population = admPopulation(CRCL = c(mean = 60, sd = 25)),
    n = 50, times = c(1, 2, 4),
    dose = doseBands(CRCL, 30, c(100, 200), ii = c(24, 12), addl = c(2, 6),
                     dur = 1))))
  expect_equal(vapply(m, function(x) ev1(x)$ii[1], 0), c(24, 12), ignore_attr = TRUE)
  expect_equal(vapply(m, function(x) ev1(x)$addl[1], 0), c(2, 6), ignore_attr = TRUE)
  expect_true(all(vapply(m, function(x) ev1(x)$dur[1] == 1, logical(1))))
  expect_error(doseBands(CRCL, 30, c(100, 200), ii = c(24, 12, 6)),
               "one per band")
  # a function: amt, ii, addl and dur all read the covariate
  f <- function(WT) rxode2::et(amt = 2 * WT, ii = 12 + WT / 10, addl = 3,
                               dur = WT / 50)
  m <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_fitwt, population = admPopulation(WT = c(mean = 75, sd = 16)),
    n = 50, times = c(1, 2, 4), strata_nodes = 3L, dose = f)))
  for (x in m) {
    d <- ev1(x)
    expect_equal(c(d$amt[1], d$ii[1], d$dur[1]),
                 c(2 * x$cov$WT, 12 + x$cov$WT / 10, x$cov$WT / 50),
                 tolerance = 1e-10)
  }
})

.sa_oral <- function() {
  ini({ tcl <- log(7); tv <- log(30); tka <- log(0.9); eta.cl ~ 0.1; add.sd <- 0.3 })
  model({ cl <- exp(tcl + eta.cl); v <- exp(tv); ka <- exp(tka)
    d/dt(depot) = -ka * depot
    d/dt(centr) = ka * depot - cl / v * centr
    cp = centr / v
    cp ~ add(add.sd) })
}

test_that("doseBands gives several simultaneous doses per band, per-band cmt", {
  skip_if_not_installed("rxode2")
  ev1 <- function(x) as.data.frame(x$ev)
  m <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_oral, population = admPopulation(CRCL = c(mean = 60, sd = 25)),
    n = 50, times = c(1, 2, 4),
    dose = doseBands(CRCL, 30, amt = list(c(100, 20), c(200, 40)),
                     cmt = list(c("depot", "centr")), dur = list(c(0, 1))))))
  for (i in 1:2) {
    d <- ev1(m[[i]]); d <- d[d$evid != 0, ]
    expect_equal(nrow(d), 2L)
    expect_equal(d$amt, list(c(100, 20), c(200, 40))[[i]])
    expect_equal(as.character(d$cmt), c("depot", "centr"))
  }
  # one cmt per band
  m <- admixr2:::.admMaterialise(admStudies(s = admStudy(
    model = .sa_oral, population = admPopulation(CRCL = c(mean = 60, sd = 25)),
    n = 50, times = c(1, 2, 4),
    dose = doseBands(CRCL, 30, amt = c(100, 200), cmt = c("depot", "centr")))))
  expect_equal(vapply(m, function(x) as.character(ev1(x)$cmt[1]), ""),
               c("depot", "centr"), ignore_attr = TRUE)
  expect_match(format(doseBands(CRCL, 30, list(c(1, 2), 3))), "1+2", fixed = TRUE)
})

# -- a band's dose that itself depends on a covariate (per = WT, functions) ----

.sa_popwc <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 50, sd = 20),
                           cor = c(WT.CRCL = 0.6))

test_that("doseBands(per = ) builds, prints and checks a mg/kg-by-band table", {
  b <- doseBands(CRCL, breaks = 30, amt = c(5, 10), per = WT)
  expect_identical(b$per, "WT")
  expect_identical(doseBands(CRCL, 30, c(5, 10), per = "WT"), b)
  expect_identical(format(b), "CRCL < 30: 5 x WT; CRCL >= 30: 10 x WT")
  expect_identical(format(doseBands(CRCL, 30, list(function(WT) 5 * WT, 300))),
                   "CRCL < 30: f(WT); CRCL >= 30: 300")
  expect_identical(admixr2:::.admDoseCovs(b), c("CRCL", "WT"))
  expect_error(doseBands(CRCL, 30, list(function(WT) 5 * WT, 3), per = WT),
               "`per` multiplies numeric amounts")
  expect_error(doseBands(CRCL, 30, list(function() 5, 3)), "named arguments")
  expect_error(doseBands(CRCL, 30, list(function(...) 5, 3)), "named arguments")
  expect_error(doseBands(CRCL, 30, list("a", 3)), "a function of covariates")
  # timing is still checked with a function band
  expect_error(doseBands(CRCL, 30, list(function(WT) WT, 3), ii = c(1, 2, 3)),
               "one per band")
})

test_that("doseBands(per = WT) splits exactly at the band and conditions WT on it", {
  skip_if_not_installed("rxode2")
  s <- admStudy(model = .sa_noccr, population = .sa_popwc, n = 100,
                times = c(1, 2, 4), strata_nodes = 4L,
                dose = doseBands(CRCL, breaks = 30, amt = c(5, 10), per = WT))
  m <- admixr2:::.admMaterialise(admStudies(s = s))
  b1 <- grep("_CRCLb1m", names(m), value = TRUE)
  b2 <- grep("_CRCLb2m", names(m), value = TRUE)
  expect_length(b1, 16L); expect_length(b2, 16L)  # CRCL x WT nodes per band
  nn <- vapply(m, function(x) x$n, 0)
  wt <- vapply(m, function(x) x$cov$WT, 0)
  cr <- vapply(m, function(x) x$cov$CRCL, 0)
  # the band edge is EXACT: n splits by P(CRCL < 30) from the declared margin
  spec <- admixr2:::.admCovDistCanon(.sa_popwc)$CRCL
  p1 <- stats::plnorm(30, spec$meanlog, spec$sdlog)
  expect_equal(sum(nn[b1]), 100 * p1, tolerance = 1e-6)
  expect_equal(sum(nn[b2]), 100 * (1 - p1), tolerance = 1e-6)
  expect_true(all(cr[b1] < 30) && all(cr[b2] >= 30))
  # each node's dose is its band's mg/kg times its WT
  amt <- vapply(m, function(x) as.data.frame(x$ev)$amt[1], 0)
  expect_equal(amt[b1], 5 * wt[b1]); expect_equal(amt[b2], 10 * wt[b2])
  # WT is conditioned on the band through the full-margin latent: the joint
  # grid over (CRCL, WT) put E[WT] at 75 in BOTH bands against 63.9 / 76.6
  X <- covDraw(admixr2:::.admCovDistCanon(.sa_popwc), n = 200000L)
  wm <- function(i) sum(nn[i] * wt[i]) / sum(nn[i])
  expect_equal(wm(b1), mean(X[X[, "CRCL"] < 30, "WT"]), tolerance = 0.01)
  expect_equal(wm(b2), mean(X[X[, "CRCL"] >= 30, "WT"]), tolerance = 0.01)
})

test_that("a band's function is cut into nodes; a numeric band stays one study", {
  skip_if_not_installed("rxode2")
  pop <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 50, sd = 20))
  f <- function(WT) pmin(10 * WT, 900)
  s <- suppressWarnings(admStudy(
    model = .sa_noccr, population = pop, n = 100, times = c(1, 2, 4),
    strata_nodes = 5L,
    dose = doseBands(CRCL, breaks = 30, amt = list(300, f), ii = 24, addl = 2)))
  m <- admixr2:::.admMaterialise(admStudies(s = s))
  expect_true("s_CRCLb1" %in% names(m))           # plain amount: one study
  b2 <- grep("_CRCLb2m", names(m), value = TRUE)
  expect_length(b2, 5L)                            # CRCL independent: WT nodes only
  expect_equal(sum(vapply(m, function(x) x$n, 0)), 100, tolerance = 1e-8)
  for (nm in b2) {
    d <- as.data.frame(m[[nm]]$ev)
    expect_equal(d$amt[1], f(m[[nm]]$cov$WT))
    expect_equal(c(d$ii[1], d$addl[1]), c(24, 2))
  }
  # CRCL still varies inside the band, truncated to it
  q <- m[[b2[1]]]$cov_dist$CRCL$quantile(c(0.001, 0.999))
  expect_true(all(q >= 30))
})

test_that("a band's dose is checked at its nodes when the study is written", {
  popn <- suppressWarnings(admPopulation(WT = c(mean = 70, sd = 20),
                                         CRCL = c(mean = 50, sd = 20),
                                         dist = "normal"))
  st <- function(...) admStudy(model = .sa_noccr, n = 10, times = 1:2, ...)
  # a NORMAL weight's tail node is below 0 kg: named by band and node
  expect_error(st(population = popn,
                  dose = doseBands(CRCL, 30, c(5, 10), per = WT)),
               "in band .*at WT = -")
  expect_s3_class(st(population = popn, subgroup = list(WT = c(40, 110)),
                     dose = doseBands(CRCL, 30, c(5, 10), per = WT)), "admStudy")
  # a band's function may return a whole et() table
  expect_s3_class(st(population = .sa_popwc,
                     dose = doseBands(CRCL, 30, list(function(WT) rxode2::et(amt = WT), 1))),
                  "admStudy")
  expect_error(st(population = admPopulation(CRCL = c(mean = 50, sd = 20)),
                  dose = doseBands(CRCL, 30, c(5, 10), per = WT)),
               "does not declare")
  expect_error(st(population = .sa_popwc, at = list(WT = 70),
                  dose = doseBands(CRCL, 30, c(5, 10), per = WT)), "`at` pins")
})

test_that("a dose function with a range on a correlated covariate conditions on it", {
  skip_if_not_installed("rxode2")
  # the joint grid mapped the truncated CRCL through its own uniform, so WT
  # never felt the range: E[WT] came out at the population 75 against 67.6
  s <- admStudy(model = .sa_noccr, population = .sa_popwc, n = 100,
                times = c(1, 2, 4), strata_nodes = 5L,
                subgroup = list(CRCL = c(15, 40)),
                dose = function(WT, CRCL) 2 * WT + CRCL)
  m <- admixr2:::.admMaterialise(admStudies(s = s))
  nn <- vapply(m, function(x) x$n, 0)
  xy <- cbind(vapply(m, function(x) x$cov$WT, 0), vapply(m, function(x) x$cov$CRCL, 0))
  X <- covDraw(admixr2:::.admCovDistCanon(.sa_popwc), n = 200000L)
  X <- X[X[, "CRCL"] >= 15 & X[, "CRCL"] <= 40, ]
  expect_equal(sum(nn * xy[, 1]) / sum(nn), mean(X[, "WT"]), tolerance = 0.01)
  expect_equal(sum(nn * xy[, 2]) / sum(nn), mean(X[, "CRCL"]), tolerance = 0.01)
  expect_equal(stats::cov.wt(xy, wt = nn / sum(nn), cor = TRUE)$cor[1, 2],
               stats::cor(X[, "WT"], X[, "CRCL"]), tolerance = 0.02)
})

test_that("a step or a cap in a dose rule is found and named, for any covariates", {
  st <- function(...) admStudy(model = .sa_noccr, n = 10, times = 1:2,
                               population = .sa_popwc, ...)
  # a step in CRCL under a dose of WT and CRCL used to pass silently
  w <- tryCatch(st(dose = function(WT, CRCL) ifelse(CRCL < 30, 5, 10) * WT),
                warning = function(w) conditionMessage(w))
  expect_match(w, "jumps where CRCL is about 30 ")
  expect_match(w, "doseBands(CRCL, breaks = 30,", fixed = TRUE)
  expect_warning(st(dose = function(WT) pmin(15 * WT, 1100)),
                 "bends sharply where WT")
  # smooth rules, one or several covariates, et() or not: silent
  expect_warning(st(dose = function(WT, CRCL) 2 * WT + CRCL), NA)
  expect_warning(st(dose = function(WT, CRCL)
    rxode2::et(amt = 2 * WT + CRCL, ii = 12, addl = 3)), NA)
  expect_warning(admStudy(model = .sa_fitwt, n = 10, times = 1:2,
                          population = admPopulation(WT = c(mean = 75, sd = 16),
                                                     SEX = c(male = 0.4)),
                          dose = function(WT, SEX) 2 * WT * (1 + 0.1 * SEX)), NA)
  # a step written as et() is found point by point
  expect_warning(st(dose = function(CRCL) rxode2::et(amt = if (CRCL < 30) 100 else 200)),
                 "jumps where CRCL is about 30 ")
  # inside a band, the warning names the band
  expect_warning(st(dose = doseBands(CRCL, 30, list(function(WT) 5 * WT,
                                                    function(WT) pmin(10 * WT, 750)))),
                 "the dose in band .CRCL >= 30. is not smooth: it bends")
  expect_warning(st(dose = doseBands(CRCL, 30, c(5, 10), per = WT)), NA)
})

# -- rxode2 is the input: et() arguments, et() bands, c()/seq()/rbind() ------

.sa_ev <- function(d, k, cov = list(WT = 70)) {
  x <- as.data.frame(admixr2:::.admDoseBandEv(d, k, cov))
  x[x$evid != 0, intersect(c("time", "amt", "ii", "addl", "evid"), names(x)),
    drop = FALSE]
}

test_that("doseBands() takes every et() argument, by rxode2's own list", {
  ok <- admixr2:::.admEtArgs()
  # read from rxode2, not written here: whatever et.default() takes
  expect_identical(ok, setdiff(names(formals(utils::getS3method("et", "default"))),
                               c("x", "...", "amt", "envir")))
  expect_true(all(c("ii", "addl", "until", "evid", "ss", "rate", "dur") %in% ok))
  # passed straight to et(): evid, units, until (inclusive, as in rxode2)
  expect_equal(.sa_ev(doseBands(CRCL, 30, c(1, 2), evid = 4), 2)$evid, 4)
  expect_equal(.sa_ev(doseBands(CRCL, 30, c(1, 2), ii = 12, until = 120), 1)$addl, 10)
  # a typo is refused (et() would ignore it), naming rxode2's arguments
  expect_error(doseBands(CRCL, 30, c(1, 2), adl = 6), "not an rxode2::et\\(\\) argument")
  # what a dose rule cannot be is read off the table et() built
  expect_error(doseBands(CRCL, 30, c(1, 2), addSampling = TRUE), "observation")
  expect_error(doseBands(CRCL, 30, c(1, 2), ii = 1, addl = 1, length.out = 3),
               "holds no dose")
})

test_that("et() units pass through doseBands() and show in its table", {
  # rxode2 needs the suggested `units` package for amountUnits/timeUnits
  skip_if_not_installed("units")
  expect_s3_class(as.data.frame(admixr2:::.admDoseBandEv(
    doseBands(CRCL, 30, c(1, 2), amountUnits = "mg"), 1))$amt, "units")
  expect_match(admixr2:::.admDoseTable(doseBands(CRCL, 30, c(5, 10), per = WT,
                                                 amountUnits = "mg"))$amt[1],
               "5 x WT \\[mg\\]")
})

test_that("a band may be an et() table, or a function returning one", {
  b <- doseBands(CRCL, 30, amt = list(
    rxode2::et(amt = 100, ii = 24, addl = 6),
    rxode2::et(amt = 400, dur = 1) |> rxode2::et(amt = 200, time = 12, ii = 12, addl = 12)))
  expect_equal(.sa_ev(b, 2)$amt, c(400, 200))
  expect_equal(.sa_ev(b, 2)$time, c(0, 12))
  expect_error(doseBands(CRCL, 30, list(rxode2::et(amt = 1), 2), ii = 12),
               "whole et\\(\\) table")
  expect_error(doseBands(CRCL, 30, list(rxode2::et(amt = -1), 2)), "non-negative")
  f <- doseBands(CRCL, 30, amt = list(function(WT) rxode2::et(amt = 5 * WT, ii = 24, addl = 2), 100))
  expect_equal(.sa_ev(f, 1)[, c("amt", "addl")], data.frame(amt = 350, addl = 2),
               ignore_attr = TRUE)
  g <- doseBands(CRCL, 30, amt = list(function(WT) rxode2::et(amt = WT), 1), ii = 12, addl = 1)
  expect_error(admixr2:::.admDoseBandEv(g, 1, list(WT = 70)), "carries its own timing")
})

test_that("c() and seq() run phases in sequence per band, as rxode2::etSeq() does", {
  iv   <- doseBands(CRCL, breaks = c(25, 50, 70), amt = c(1.25, 2.5, 2.5, 5),
                    per = WT, cmt = "centr", dur = 1, ii = c(24, 24, 12, 12),
                    addl = c(4, 4, 9, 9))
  oral <- doseBands(CRCL, breaks = c(25, 50, 70), amt = c(5, 5, 10, 10),
                    per = WT, cmt = "depot", ii = 24, addl = 15)
  d <- c(iv, oral)
  expect_identical(admixr2:::.admDoseCovs(d), c("CRCL", "WT"))
  # each band is exactly etSeq() of the two phases' bands
  for (k in 1:4) {
    ref <- rxode2::etSeq(admixr2:::.admDoseBandEv(iv, k, list(WT = 70)),
                         admixr2:::.admDoseBandEv(oral, k, list(WT = 70)))
    expect_equal(as.data.frame(admixr2:::.admDoseBandEv(d, k, list(WT = 70))),
                 as.data.frame(ref))
  }
  # the oral phase starts where the IV phase ends, at either interval
  expect_equal(.sa_ev(d, 1)$time, c(0, 120))
  expect_equal(.sa_ev(d, 4)$time, c(0, 120))
  expect_equal(.sa_ev(seq(iv, oral), 3), .sa_ev(d, 3))
  # different cut points merge; each merged band takes its phases' bands
  d2 <- c(iv, doseBands(CRCL, breaks = 30, amt = c(100, 200), cmt = "depot"))
  expect_equal(d2$breaks, c(25, 30, 50, 70))
  expect_equal(.sa_ev(d2, 2)$amt, c(175, 100))    # 25-30
  expect_equal(.sa_ev(d2, 3)$amt, c(175, 200))    # 30-50
  # an et() table is a phase every band gets; with no `ii` anywhere, etSeq()'s
  # 24-h spacing is announced ONCE, at c()
  expect_warning(ce <- c(doseBands(CRCL, 30, c(1, 2)), rxode2::et(amt = 9)),
                 "none of these phases sets a dosing interval")
  expect_equal(.sa_ev(ce, 2)$amt, c(2, 9))
  expect_equal(.sa_ev(ce, 2)$time, c(0, 24))
  expect_error(c(iv, doseBands(WT, 60, c(1, 2))), "SAME covariate")
  expect_error(c(iv, "a lot"), "can be combined")
})

test_that("rbind() merges phases by time, as rxode2::etRbind() does", {
  po <- doseBands(CRCL, 30, c(500, 1000), cmt = "depot")
  iv <- doseBands(CRCL, 30, c(100, 200), cmt = "centr", dur = 1)
  r  <- rbind(po, iv)
  for (k in 1:2)
    expect_equal(as.data.frame(admixr2:::.admDoseBandEv(r, k)),
                 as.data.frame(rxode2::etRbind(admixr2:::.admDoseBandEv(po, k),
                                               admixr2:::.admDoseBandEv(iv, k))))
  # a loading dose for everyone, the banded dose from 12 h
  ld <- rbind(doseBands(CRCL, 30, c(250, 500), time = 12, ii = 12, addl = 2),
              rxode2::et(amt = 1000, dur = 1))
  expect_equal(.sa_ev(ld, 2)$time, c(0, 12))
  expect_equal(.sa_ev(ld, 2)$amt, c(1000, 500))
})

test_that("a dose rule prints as the event table rxode2 built", {
  iv   <- doseBands(CRCL, breaks = 30, amt = c(2.5, 5), per = WT, cmt = "centr",
                    dur = 1, ii = c(24, 12), addl = c(4, 9))
  oral <- doseBands(CRCL, breaks = 30, amt = c(5, 10), per = WT, cmt = "depot",
                    ii = 24, addl = 15)
  tab <- admixr2:::.admDoseTable(c(iv, oral))
  # columns and order are rxode2's own
  ref <- names(as.data.frame(admixr2:::.admDoseBandEv(c(iv, oral), 1, list(WT = 70))))
  expect_identical(names(tab)[-1L], setdiff(ref, "evid"))
  expect_equal(tab$CRCL, c("< 30", "", ">= 30", ""))
  expect_equal(tab$amt, c("2.5 x WT", "5 x WT", "5 x WT", "10 x WT"))
  expect_equal(tab$time, c("0", "120", "0", "120"))
  expect_output(print(c(iv, oral)), "Dosing by CRCL band:")
  # an unset cmt is shown as the default compartment, next to time
  t2 <- admixr2:::.admDoseTable(doseBands(CRCL, 30, c(100, 200)), default_cmt = "depot")
  expect_equal(t2$cmt, c("depot (default)", "depot (default)"))
  expect_identical(names(t2)[2:3], c("time", "cmt"))
  # amounts are formatted one by one, units kept
  expect_equal(admixr2:::.admDoseTable(suppressWarnings(c(doseBands(CRCL, 30, c(1, 2)),
                                         rxode2::et(amt = 1000))))$amt,
               c("1", "1000", "2", "1000"))
  expect_equal(admixr2:::.admDoseTable(doseBands(CRCL, 30,
    list(function(WT) 5 * WT, 300)))$amt, c("f(WT)", "300"))
})

test_that("an infusion with no cmt into an oral depot warns; the table names it", {
  st <- function(model, dose) admStudy(model = model, n = 10, times = 1:2,
                                       population = .sa_popwc, dose = dose)
  iv <- doseBands(CRCL, 30, c(250, 500), dur = 1)
  w <- tryCatch(st(.sa_oral, iv), warning = conditionMessage)
  expect_match(w, "goes to the model's default dosing compartment, .depot.")
  expect_match(w, "cmt = \"centr\"", fixed = TRUE)
  # the same through c(), an et() table and a dose function
  expect_warning(st(.sa_oral, rxode2::et(amt = 100, dur = 1)), "default dosing")
  ivpo <- suppressWarnings(c(iv, doseBands(CRCL, 30, c(1, 2), cmt = "depot")))
  expect_warning(st(.sa_oral, ivpo), "default dosing")
  expect_warning(st(.sa_oral, function(WT) rxode2::et(amt = 2 * WT, dur = 1)),
                 "default dosing")
  # silent: a named compartment, a bolus (oral by default), an IV-only model
  expect_warning(st(.sa_oral, doseBands(CRCL, 30, c(250, 500), dur = 1,
                                        cmt = "centr")), NA)
  expect_warning(st(.sa_oral, doseBands(CRCL, 30, c(250, 500))), NA)
  expect_warning(st(.sa_noccr, iv), NA)            # linCmt without ka: central
  # print() of the study resolves the default for this model
  expect_output(print(suppressWarnings(st(.sa_oral, iv))), "depot \\(default\\)")
  expect_output(print(st(.sa_noccr, iv)), "central \\(default\\)")
})

test_that("combined phases expand and are checked like one doseBands()", {
  skip_if_not_installed("rxode2")
  iv   <- doseBands(CRCL, breaks = 30, amt = c(2.5, 5), per = WT, dur = 1,
                    cmt = "centr", ii = c(24, 12), addl = c(4, 9))
  oral <- doseBands(CRCL, breaks = 30, amt = c(250, 500), cmt = "depot",
                    ii = 24, addl = 15)
  s <- admStudy(model = .sa_oral, population = .sa_popwc, n = 40,
                times = c(1, 100, 200), strata_nodes = 3L, dose = c(iv, oral))
  expect_output(print(s), ">= 30 +0 +centr +5 x WT")
  m <- admixr2:::.admMaterialise(admStudies(s = s))
  expect_equal(sum(vapply(m, function(x) x$n, 0)), 40, tolerance = 1e-8)
  for (x in m) {
    e <- as.data.frame(x$ev); e <- e[e$evid != 0, ]
    hi <- x$cov$CRCL >= 30
    expect_equal(e$amt, c((if (hi) 5 else 2.5) * x$cov$WT, if (hi) 500 else 250),
                 tolerance = 1e-10)
    expect_equal(e$time, c(0, 120))
  }
  # IOV dose times come from rxode2::etExpand()
  expect_equal(admixr2:::.admEtDoseTimes(rxode2::et(amt = 1, ii = 24, addl = 3)),
               c(0, 24, 48, 72))
  # the step/cap check totals the event table, addl doses included
  expect_equal(admixr2:::.admDoseTotal(rxode2::et(amt = 10, ii = 12, addl = 4)), 50)
})

# -- PR #169 review -----------------------------------------------------------

test_that("two ranged dosing covariates are conditioned on the whole rectangle", {
  # cutting the first from its own truncated margin ignored how the second's
  # range reweights it: WT 61.11 against 63.11 for CRCL < 30, WT in 40-80
  X <- covDraw(admixr2:::.admCovDistCanon(.sa_popwc), n = 400000L)
  for (cr in list(list(CRCL = c(15, 40), WT = c(60, 100)),
                  list(CRCL = c(-Inf, 30), WT = c(40, 80)))) {
    st <- admixr2:::.admCovStrata(.sa_popwc, c("CRCL", "WT"), 7L, warn_range = FALSE, cov_range = cr)
    w  <- vapply(st, function(z) z$weight, 0)
    xy <- cbind(WT = vapply(st, function(z) z$cov$WT, 0),
                CRCL = vapply(st, function(z) z$cov$CRCL, 0))
    sel <- X[, "CRCL"] >= cr$CRCL[1] & X[, "CRCL"] <= cr$CRCL[2] &
           X[, "WT"] >= cr$WT[1] & X[, "WT"] <= cr$WT[2]
    expect_equal(sum(w), 1, tolerance = 1e-10)
    expect_true(all(xy[, "WT"] >= cr$WT[1] & xy[, "WT"] <= cr$WT[2]))
    expect_equal(sum(w * xy[, "WT"]), mean(X[sel, "WT"]), tolerance = 0.003)
    expect_equal(sum(w * xy[, "CRCL"]), mean(X[sel, "CRCL"]), tolerance = 0.003)
  }
  # the usual case: per = WT with an enrolled WT range, through a study
  skip_if_not_installed("rxode2")
  s <- admStudy(model = .sa_noccr, population = .sa_popwc, n = 60,
                times = c(1, 4, 12), subgroup = list(WT = c(40, 110)), strata_nodes = 5L,
                dose = doseBands(CRCL, breaks = 30, amt = c(5, 10), per = WT))
  m  <- admixr2:::.admMaterialise(admStudies(s = s))
  nn <- vapply(m, function(x) x$n, 0); wt <- vapply(m, function(x) x$cov$WT, 0)
  b1 <- grepl("_CRCLb1m", names(m))
  sel <- X[, "WT"] >= 40 & X[, "WT"] <= 110
  expect_equal(sum(nn), 60, tolerance = 1e-8)
  expect_equal(sum(nn[b1] * wt[b1]) / sum(nn[b1]),
               mean(X[sel & X[, "CRCL"] < 30, "WT"]), tolerance = 0.003)
  expect_equal(sum(nn[!b1] * wt[!b1]) / sum(nn[!b1]),
               mean(X[sel & X[, "CRCL"] >= 30, "WT"]), tolerance = 0.003)
})

test_that("three ranged, correlated covariates are conditioned on the whole box", {
  pop3 <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 50, sd = 20),
                        AGE = c(mean = 60, sd = 12),
                        cor = c(WT.CRCL = 0.6, WT.AGE = 0.3, CRCL.AGE = -0.4))
  X  <- covDraw(admixr2:::.admCovDistCanon(pop3), n = 400000L)
  cr <- list(CRCL = c(-Inf, 30), WT = c(40, 80), AGE = c(30, 80))
  st <- admixr2:::.admCovStrata(pop3, c("CRCL", "WT", "AGE"), 7L,
                                warn_range = FALSE, cov_range = cr)
  w  <- vapply(st, function(z) z$weight, 0)
  M  <- t(vapply(st, function(z) unlist(z$cov[c("WT", "CRCL", "AGE")]), numeric(3)))
  s  <- X[, "CRCL"] <= 30 & X[, "WT"] >= 40 & X[, "WT"] <= 80 &
        X[, "AGE"] >= 30 & X[, "AGE"] <= 80
  expect_equal(sum(w), 1, tolerance = 1e-10)
  expect_equal(colSums(M * w), colMeans(X[s, c("WT", "CRCL", "AGE")]),
               tolerance = 0.003, ignore_attr = TRUE)
})

test_that("plain stratify conditions on a correlated covariate's range", {
  skip_if_not_installed("rxode2")
  # the source model estimates both coefficients, so both are stratified;
  # with CRCL enrolled at 15-40 the WT strata sat at the population's 75 kg
  mod <- function() {
    ini({ tcl <- log(5); bwt <- 0.75; bcr <- 0.5; tv <- log(50)
          eta.cl ~ 0.09; add.err <- 0.1 })
    model({ cl <- exp(tcl + bwt * log(WT / 70) + bcr * log(CRCL / 50) + eta.cl)
            v <- exp(tv); cp <- linCmt(); cp ~ add(add.err) })
  }
  s <- admStudy(model = mod, n = 100, times = c(1, 4, 12), population = .sa_popwc,
                subgroup = list(CRCL = c(15, 40)), dose = 100, strata_nodes = 5L)
  m  <- suppressWarnings(admixr2:::.admMaterialise(admStudies(s = s)))
  nn <- vapply(m, function(x) x$n, 0)
  X  <- covDraw(admixr2:::.admCovDistCanon(.sa_popwc), n = 400000L)
  X  <- X[X[, "CRCL"] >= 15 & X[, "CRCL"] <= 40, ]
  expect_equal(sum(nn * vapply(m, function(x) x$cov$WT, 0)) / sum(nn),
               mean(X[, "WT"]), tolerance = 0.003)
  # a range on an uncorrelated pair keeps the joint grid, unchanged
  pop0 <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 50, sd = 20))
  expect_null(admixr2:::.admCovStrataSeq(admixr2:::.admCovDistCanon(pop0),
                c("CRCL", "WT"), 5L, 32768L, list(CRCL = c(15, 40))))
})

test_that("bands split n over two correlated enrolled ranges", {
  skip_if_not_installed("rxode2")
  pop3 <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 50, sd = 20),
                        AGE = c(mean = 60, sd = 12),
                        cor = c(WT.CRCL = 0.6, CRCL.AGE = -0.4))
  X <- covDraw(admixr2:::.admCovDistCanon(pop3), n = 400000L)
  sel <- X[, "WT"] >= 40 & X[, "WT"] <= 70 & X[, "AGE"] >= 60
  s <- admStudy(model = .sa_noccr, population = pop3, n = 100, times = c(1, 4),
                subgroup = list(WT = c(40, 70), AGE = c(60, 120)), strata_nodes = 3L,
                dose = doseBands(CRCL, 30, c(250, 500)))
  m  <- suppressWarnings(admixr2:::.admMaterialise(admStudies(s = s)))
  nn <- vapply(m, function(x) x$n, 0)
  expect_equal(sum(nn[grepl("_CRCLb1", names(m))]) / sum(nn),
               mean(X[sel, "CRCL"] < 30), tolerance = 0.01)
})

test_that("an et() phase is checked like a band's", {
  expect_error(rbind(doseBands(CRCL, 30, c(250, 500)),
                     rxode2::et(amt = 1000) |> rxode2::et(seq(0, 24, 4))),
               "added for every band has observation records")
  expect_error(c(doseBands(CRCL, 30, c(1, 2)), rxode2::et(amt = -5)), "non-negative")
})

test_that("a number is a wait in c()/seq(), as in rxode2::etSeq(), and refused in rbind()", {
  d <- c(doseBands(CRCL, 30, c(1, 2), ii = 24, addl = 1), 12,
         doseBands(CRCL, 30, c(3, 4)))
  # last dose at 24, then a 12-h wait after the interval: as etSeq() does it
  ref <- rxode2::etSeq(rxode2::et(amt = 1, ii = 24, addl = 1), 12, rxode2::et(amt = 3))
  expect_equal(.sa_ev(d, 1)$time, as.numeric(as.data.frame(ref)$time))
  expect_match(format(d), "wait 12 h")
  expect_error(rbind(doseBands(CRCL, 30, c(1, 2)), 5), "a number is not")
})

test_that("rounding is not a cap; a cap still is", {
  pop <- admPopulation(WT = c(mean = 75, sd = 12))
  st  <- function(f) admStudy(model = .sa_fitwt, n = 10, times = 1:2,
                              population = pop, dose = f)
  expect_warning(st(function(WT) round(5 * WT)), NA)
  expect_warning(st(function(WT) pmin(15 * WT, 1100)), "bends sharply")
  x <- seq(40, 110, length.out = 101)
  expect_null(admixr2:::.admDoseRoughAlong(x, round(5 * x)))
})

test_that("the depot check is per band, counts cmt = 1, and never suggests NA", {
  ui <- suppressMessages(rxode2::rxode2(.sa_oral))
  # band 1 cannot be built at the medians; band 2 is still checked
  d <- doseBands(CRCL, 30, amt = list(function(WT) if (WT > 0) stop("no") else 1, 500),
                 dur = 1)
  expect_warning(admixr2:::.admDoseCheckCmt(d, ui, "s", .sa_popwc), "default dosing")
  expect_warning(admixr2:::.admDoseCheckCmt(
    doseBands(CRCL, 30, c(1, 2), dur = 1, cmt = 1), ui, "s", .sa_popwc), "default dosing")
  # naming the depot is a choice (zero-order absorption), not a slip
  expect_warning(admixr2:::.admDoseCheckCmt(
    doseBands(CRCL, 30, c(1, 2), dur = 1, cmt = "depot"), ui, "s", .sa_popwc), NA)
  dep <- function() {
    ini({ tcl <- log(5); tv <- log(50); eta.cl ~ 0.09; add.err <- 0.1 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv)
            d/dt(depot) = -cl / v * depot; cp = depot / v; cp ~ add(add.err) })
  }
  w <- tryCatch(admixr2:::.admDoseCheckCmt(doseBands(CRCL, 30, c(1, 2), dur = 1),
                  suppressMessages(rxode2::rxode2(dep)), "s", .sa_popwc),
                warning = conditionMessage)
  expect_match(w, "no other compartment")
  expect_false(grepl("NA", w, fixed = TRUE))
})

test_that("every kind of dose object declares every field", {
  f <- c("covariate", "breaks", "amt", "timing", "per", "parts", "how", "fixed", "ev")
  b <- doseBands(CRCL, 30, c(1, 2), ii = 24, addl = 1)
  expect_named(b, f)
  expect_named(c(b, b), f)
  expect_named(c(b, rxode2::et(amt = 1))[["parts"]][[2L]], f)
})

# -- PR #169 second review ------------------------------------------------------

test_that("bands split n over a correlated covariate's enrolled range", {
  skip_if_not_installed("rxode2")
  # CrCl < 30 is 12.9% of the population but 27.4% of those enrolled at
  # WT 40-70 when WT and CRCL correlate at 0.6
  X <- covDraw(admixr2:::.admCovDistCanon(.sa_popwc), n = 400000L)
  ref <- mean(X[X[, "WT"] >= 40 & X[, "WT"] <= 70, "CRCL"] < 30)
  for (dose in list(doseBands(CRCL, 30, c(250, 500)),
                    doseBands(CRCL, 30, c(5, 10), per = WT))) {
    s <- admStudy(model = .sa_noccr, population = .sa_popwc, n = 100,
                  times = c(1, 4), subgroup = list(WT = c(40, 70)), strata_nodes = 3L,
                  dose = dose)
    m  <- admixr2:::.admMaterialise(admStudies(s = s))
    nn <- vapply(m, function(x) x$n, 0)
    expect_equal(sum(nn), 100, tolerance = 1e-8)
    expect_equal(sum(nn[grepl("_CRCLb1", names(m))]) / 100, ref, tolerance = 0.01)
  }
  # without a correlated range the shares are the banded covariate's own
  pop0 <- admPopulation(WT = c(mean = 75, sd = 12), CRCL = c(mean = 50, sd = 20))
  expect_null(admixr2:::.admDoseBandShares(admixr2:::.admCovDistCanon(pop0), "CRCL",
                list(c(-Inf, 30), c(30, Inf)), list(WT = c(40, 70))))
})

test_that("a step in another covariate is not advised as a cut on the banded one", {
  w <- tryCatch(admStudy(model = .sa_noccr, n = 10, times = 1:2, population = .sa_popwc,
                         dose = doseBands(CRCL, 30, amt = list(
                           function(WT) ifelse(WT < 70, 250, 500), 600))),
                warning = conditionMessage)
  expect_match(w, "jumps where WT is about 70")
  expect_false(grepl("doseBands(CRCL, breaks", w, fixed = TRUE))
  expect_match(w, "splits exactly on CRCL only")
})

test_that("the 24-h etSeq() notice looks at every band", {
  expect_warning(c(doseBands(CRCL, 30, amt = list(rxode2::et(amt = 250, ii = 24, addl = 3),
                                                  rxode2::et(amt = 500))),
                   doseBands(CRCL, 30, amt = c(250, 500))),
                 "in at least one band")
})

test_that("a band function returning et() is shown for what it is", {
  fb <- doseBands(CRCL, 30, amt = list(
    function(WT) rxode2::et(amt = 5 * WT, ii = 12, addl = 3), function(WT) 10 * WT))
  tab <- admixr2:::.admDoseTable(fb)
  expect_equal(tab$amt[1], "f(WT) -> et()")
  expect_equal(tab$time[1], "?")
  expect_output(print(fb), "\\? : set by that band's function")
  # at known covariates it is built for real, with its own timing
  tab2 <- admixr2:::.admDoseTable(fb, cov = list(WT = 70, CRCL = 50))
  expect_equal(tab2$amt[1], "350")
  expect_equal(tab2$ii[1], "12")
  expect_true(attr(tab2, "built_at"))
  skip_if_not_installed("rxode2")
  expect_output(print(admStudy(model = .sa_noccr, n = 10, times = 1:2,
                               population = .sa_popwc, dose = fb)),
                "shown at .*the population medians")
})

test_that("a saturating dose is smooth; a cap and a change of mg/kg are not", {
  x <- seq(15, 110, length.out = 101)
  along <- admixr2:::.admDoseRoughAlong
  expect_null(along(x, 100 * x / (x + 10)))
  expect_null(along(x, x^3))
  expect_identical(along(x, pmin(15 * x, 900))$kind, "kink")
  expect_identical(along(x, ifelse(x < 60, 2 * x, 120 + (x - 60)))$kind, "kink")
  expect_warning(admStudy(model = .sa_noccr, n = 10, times = 1:2, population = .sa_popwc,
                          dose = function(CRCL) 100 * CRCL / (CRCL + 10)), NA)
})

test_that("a modelled rate or duration into the depot is not an IV slip", {
  ui <- suppressMessages(rxode2::rxode2(.sa_oral))
  for (v in list(list(dur = -2), list(rate = -1), list(rate = -2)))
    expect_warning(admixr2:::.admDoseCheckCmt(do.call(rxode2::et, c(list(amt = 100), v)),
                                              ui, "s"), NA)
  expect_warning(admixr2:::.admDoseCheckCmt(rxode2::et(amt = 100, rate = 50), ui, "s"),
                 "default dosing")
})

test_that(".admDoseRoughAlong tells a step from a kink from a smooth curve", {
  x <- seq(10, 100, length.out = 101)
  along <- admixr2:::.admDoseRoughAlong
  expect_null(along(x, 2 * x))
  expect_null(along(x, x^0.75))
  expect_null(along(x, exp(x / 50)))
  expect_null(along(x, rep(5, 101)))
  expect_identical(along(x, ifelse(x < 40, 1, 2))$kind, "step")
  expect_identical(along(x, ifelse(x < 40, x, 2 * x))$kind, "step")
  k <- along(x, pmin(15 * x, 900))
  expect_identical(k$kind, "kink")
  expect_lt(abs(k$at - 60), x[2] - x[1] + 1e-8)
  expect_null(along(x, c(NA, 2 * x[-1])))
})

test_that("print() of combined doseBands explains split bands (#171)", {
  iv   <- doseBands(CRCL, breaks = c(25, 50, 70), amt = c(1, 2, 3, 4), cmt = "centr", ii = 24, addl = 4)
  oral <- doseBands(CRCL, breaks = c(25, 40, 60), amt = c(5, 6, 7, 8), cmt = "depot", ii = 24, addl = 4)
  expect_output(print(c(iv, oral)), "different cut points.*25, 40, 50, 60, 70")
  # the split bands keep each phase's own dose
  out <- utils::capture.output(print(c(iv, oral)))
  expect_true(any(grepl("40 to < 50", out)))
  # identical cut points, or a single object: no note
  expect_false(any(grepl("different cut points",
                         utils::capture.output(print(c(iv, iv))))))
  expect_false(any(grepl("different cut points", utils::capture.output(print(iv)))))
})
