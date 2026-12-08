# `range` and `subgroup`: the two spans a source can state (#176).
#
# `range` is the span of the patients `population` describes. A baseline table
# reports THEIR centre and spread, so those numbers hold inside the range, and
# nobody was selected, so the other covariates keep their margins. `subgroup`
# says the source is only part of the declared population: the margin is
# truncated as it stands and the correlated covariates are conditioned.

# The reference is independent of the code under test: moments and quantiles of
# a truncated density by numerical integration.
.rr_ref <- function(fam, m, s, rng) {
  d <- if (fam == "lnorm") function(x) stats::dlnorm(x, m, s)
       else function(x) stats::dnorm(x, m, s)
  p <- if (fam == "lnorm") function(x) stats::plnorm(x, m, s)
       else function(x) stats::pnorm(x, m, s)
  Z  <- p(rng[2L]) - p(rng[1L])
  mk <- function(k) stats::integrate(function(x) x^k * d(x), rng[1L], rng[2L],
                                     rel.tol = 1e-12)$value / Z
  q  <- function(a) stats::uniroot(function(x) (p(x) - p(rng[1L])) / Z - a,
                                   rng, tol = 1e-12)$root
  mu <- mk(1)
  list(mean = mu, sd = sqrt(mk(2) - mu^2), median = q(0.5),
       q1 = q(0.25), q3 = q(0.75))
}
.rr_ln <- function(mean, sd) {
  s2 <- log1p((sd / mean)^2)
  c(log(mean) - s2 / 2, sqrt(s2))
}
# mean and sd of one margin of a population, by its own quantile function
.rr_margin <- function(pop, cv, n = 40000L) {
  u <- (seq_len(n) - 0.5) / n
  x <- admixr2:::.admCovQuantile(admixr2:::.admCovDistCanon(pop)[[cv]], u)
  c(mean = mean(x), sd = stats::sd(x), lo = min(x), hi = max(x))
}

test_that("what a covariate entry reports is read as admPopulation() honours it", {
  rp <- admixr2:::.admPopReported
  expect_identical(rp(c(mean = 75, sd = 16)), c(centre = "mean", spread = "sd"))
  expect_identical(rp(c(mean = 75, cv = 20)), c(centre = "mean", spread = "sd"))
  expect_identical(rp(c(median = 75, cv = 20)), c(centre = "median", spread = "cv"))
  expect_identical(rp(c(median = 92, iqr = c(62, 118))),
                   c(centre = "median", spread = "iqr"))
  expect_identical(rp(list(mean = 75, sd = 16, dist = "lnorm")),
                   c(centre = "mean", spread = "sd"))
  # the distribution itself, a proportion and levels report nothing, and
  # neither does a spread guessed from a min-max
  expect_null(rp(c(meanlog = 4.3, sdlog = 0.2)))
  expect_null(rp(c(male = 0.55)))
  expect_null(rp(list(values = c(0, 1), probs = c(.4, .6))))
  expect_null(rp(list(quantile = function(u) stats::qunif(u))))
  expect_null(rp(c(mean = 75, range = c(40, 120))))
})

test_that("the truncated margin has the reported mean and SD", {
  rm <- admixr2:::.admCovRematch
  p  <- .rr_ln(75, 16)
  for (rng in list(c(43, 107), c(46, 118), c(40, 135), c(55, 130), c(1e-6, 100))) {
    f <- rm("lnorm", p[1L], p[2L], rng, c(centre = "mean", spread = "sd"))
    r <- .rr_ref("lnorm", f$m, f$s, rng)
    expect_equal(r$mean, 75, tolerance = 1e-7)
    expect_equal(r$sd,   16, tolerance = 1e-7)
    # without it the spread is lost: the size of what is being repaired
    expect_lt(.rr_ref("lnorm", p[1L], p[2L], rng)$sd, 16)
  }
  for (rng in list(c(43, 107), c(46, 118), c(52, 112))) {
    f <- rm("normal", 75, 16, rng, c(centre = "mean", spread = "sd"))
    r <- .rr_ref("normal", f$m, f$s, rng)
    expect_equal(r$mean, 75, tolerance = 1e-7)
    expect_equal(r$sd,   16, tolerance = 1e-7)
  }
})

test_that("the unit a covariate is measured in does not reach the solver", {
  rm <- admixr2:::.admCovRematch
  w  <- c(centre = "mean", spread = "sd")
  f0 <- rm("normal", 75, 16, c(46, 118), w)
  for (k in c(1e-8, 1e-3, 1e6, 1e9)) {
    f <- rm("normal", 75 * k, 16 * k, c(46, 118) * k, w)
    expect_false(is.null(f))
    expect_equal(c(f$m, f$s) / k, c(f0$m, f0$s), tolerance = 1e-6)
  }
})

test_that("a median with an IQR or a CV is kept in the terms it was fitted in", {
  rm <- admixr2:::.admCovRematch
  # lognormal: the median and the RATIO of the quartiles
  f <- rm("lnorm", log(73), 0.21, c(46, 118), c(centre = "median", spread = "iqr"))
  r <- .rr_ref("lnorm", f$m, f$s, c(46, 118))
  expect_equal(r$median, 73, tolerance = 1e-7)
  expect_equal(r$q3 / r$q1, exp(0.21 * diff(stats::qnorm(c(.25, .75)))),
               tolerance = 1e-7)
  # normal: the median and the WIDTH of the quartiles
  f <- rm("normal", 75, 16, c(46, 118), c(centre = "median", spread = "iqr"))
  r <- .rr_ref("normal", f$m, f$s, c(46, 118))
  expect_equal(r$median, 75, tolerance = 1e-7)
  expect_equal(r$q3 - r$q1, 16 * diff(stats::qnorm(c(.25, .75))), tolerance = 1e-7)
  # lognormal median with a cv: sd / mean of the distribution
  s <- sqrt(log1p(0.2^2))
  f <- rm("lnorm", log(73), s, c(46, 118), c(centre = "median", spread = "cv"))
  r <- .rr_ref("lnorm", f$m, f$s, c(46, 118))
  expect_equal(r$median, 73, tolerance = 1e-7)
  expect_equal(r$sd / r$mean, 0.2, tolerance = 1e-7)
})

test_that("a spread that cannot occur inside the range has no solution", {
  rm <- admixr2:::.admCovRematch
  p  <- .rr_ln(75, 16)
  w  <- c(centre = "mean", spread = "sd")
  expect_null(rm("lnorm", p[1L], p[2L], c(60, 90), w))
  expect_null(rm("normal", 75, 12, c(55, 95), w))
  # just inside what the range can hold, it is found
  expect_false(is.null(rm("normal", 75, 11.4, c(55, 95), w)))
})

test_that("every constructor records what was reported, and only that", {
  set.seed(1)
  d <- data.frame(WT = stats::rlnorm(60, log(70), 0.2))
  p <- admPopulation(CRCL = c(mean = 80, sd = 25), SEX = c(male = 0.5),
                     HT = c(meanlog = 5.1, sdlog = 0.05),
                     BMI = c(median = 26, iqr = c(23, 30)), data = d)
  expect_setequal(names(attr(p, "reported")), c("CRCL", "BMI"))
  expect_null(attr(admPopulation(data = d), "reported"))
  expect_null(attr(admPopulation(HT = c(meanlog = 5.1, sdlog = 0.05)), "reported"))
  cd <- suppressWarnings(covDist(WT = c(mean = 75, sd = 16), dist = "lnorm"))
  expect_identical(names(attr(cd, "reported")), "WT")
})

test_that("an enrolled range bounds its margin and leaves the others as declared", {
  pop <- admPopulation(WT = c(mean = 75, sd = 16), CRCL = c(mean = 80, sd = 25),
                       cor = c(WT.CRCL = 0.45))
  out <- admixr2:::.admCovEnrol(pop, list(WT = c(46, 118)), "s")
  m <- .rr_margin(out, "WT")
  expect_gte(m[["lo"]], 46); expect_lte(m[["hi"]], 118)
  expect_equal(m[["mean"]], 75, tolerance = 1e-4)
  expect_equal(m[["sd"]],   16, tolerance = 1e-3)
  # nobody was selected: the other margin and the dependence are untouched,
  # and the bounded margin does not ask the others to be conditioned on it
  expect_identical(out$CRCL, pop$CRCL)
  expect_equal(out[["latentR"]], pop[["latentR"]])
  expect_null(out$WT[[".band"]])
  expect_identical(out$WT[[".enrolled"]], c(46, 118))
  expect_identical(admixr2:::.admCovEnrolled(out), "WT")
  expect_s3_class(out, class(pop)[1L])
  expect_identical(names(attr(out, "reported")), "CRCL")
  expect_identical(admixr2:::.admCovEnrol(pop, list(), "s"), pop)
})

test_that("a stated distribution is truncated as it stands", {
  p <- .rr_ln(75, 16)
  for (pop in list(admPopulation(WT = c(meanlog = p[1L], sdlog = p[2L])),
                   suppressMessages(admPopulation(WT = c(mean = 75, range = c(11, 139)))))) {
    sp  <- admixr2:::.admCovDistCanon(pop)$WT
    ref <- .rr_ref("lnorm", sp$meanlog, sp$sdlog, c(46, 118))
    m   <- .rr_margin(admixr2:::.admCovEnrol(pop, list(WT = c(46, 118)), "s"), "WT")
    expect_equal(m[["mean"]], ref$mean, tolerance = 1e-4)
    expect_equal(m[["sd"]],   ref$sd,   tolerance = 1e-3)
  }
})

# A source whose model ESTIMATES both effects, so it is cut into nodes along
# both, and one that mentions neither, so both are integrated over.
.rr_fit <- function() {
  ini({ tcl <- log(5); tv <- log(50); bwt <- 0.75; bcr <- 0.6
        eta.cl ~ 0.09; add.err <- 0.08 })
  model({ cl <- exp(tcl + eta.cl) * (WT / 70)^bwt * (CRCL / 90)^bcr
          v <- exp(tv); cp <- linCmt(); cp ~ add(add.err) })
}
.rr_fitwt <- function() {
  ini({ tcl <- log(5); tv <- log(50); bwt <- 0.75
        eta.cl ~ 0.09; add.err <- 0.08 })
  model({ cl <- exp(tcl + eta.cl) * (WT / 70)^bwt
          v <- exp(tv); cp <- linCmt(); cp ~ add(add.err) })
}
.rr_none <- function() {
  ini({ tcl <- log(5); tv <- log(50); eta.cl ~ 0.09; add.err <- 0.08 })
  model({ cl <- exp(tcl + eta.cl); v <- exp(tv)
          cp <- linCmt(); cp ~ add(add.err) })
}
.rr_pop2 <- function()
  admPopulation(WT = c(mean = 75, sd = 16), CRCL = c(mean = 80, sd = 25),
                cor = c(WT.CRCL = 0.6))
.rr_study <- function(model, pop, ..., dose = 200)
  admStudy(model = model, n = 100, dose = dose, times = c(1, 4, 12),
           population = pop, label = "a", ...)
.rr_mat <- function(...)
  suppressMessages(admixr2:::.admMaterialise(admStudies(a = .rr_study(...))))
.rr_nodes <- function(m, cv) {
  n <- vapply(m, `[[`, 1, "n")
  x <- vapply(m, function(s) s[["cov"]][[cv]], 1)
  mu <- sum(n * x) / sum(n)
  c(n = sum(n), mean = mu, sd = sqrt(sum(n * (x - mu)^2) / sum(n)))
}

test_that("a source cut into nodes keeps every reported mean and SD under `range`", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  for (rng in list(list(WT = c(46, 118)),
                   list(WT = c(46, 118), CRCL = c(40, 140)))) {
    # (the first case gives no range for CRCL, which is warned about)
    m <- suppressWarnings(.rr_mat(.rr_fit, .rr_pop2(), range = rng))
    w <- .rr_nodes(m, "WT"); cr <- .rr_nodes(m, "CRCL")
    expect_equal(w[["n"]], 100)
    expect_equal(w[["mean"]], 75, tolerance = 1e-3)
    expect_equal(w[["sd"]],   16, tolerance = 2e-3)
    # the correlated covariate is not narrowed: it describes the same patients
    expect_equal(cr[["mean"]], 80, tolerance = 1e-3)
    expect_equal(cr[["sd"]],   25, tolerance = 2e-3)
  }
})

test_that("a range on a covariate that is cut raises no missing-range warning", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  w <- testthat::capture_warnings(suppressMessages(admixr2:::.admMaterialise(
    admStudies(a = .rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                             range = list(WT = c(46, 118)))))))
  expect_false(any(grepl("FULL declared distribution", w)))
})

test_that("`subgroup` truncates as it stands and conditions the correlated covariate", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  m  <- suppressWarnings(.rr_mat(.rr_fit, .rr_pop2(), subgroup = list(WT = c(46, 118))))
  w  <- .rr_nodes(m, "WT"); cr <- .rr_nodes(m, "CRCL")
  p  <- .rr_ln(75, 16)
  ref <- .rr_ref("lnorm", p[1L], p[2L], c(46, 118))
  expect_equal(w[["mean"]], ref$mean, tolerance = 1e-3)
  expect_equal(w[["sd"]],   ref$sd,   tolerance = 2e-3)
  expect_lt(w[["sd"]], 15)
  # part of the population was left out, so its partner narrows with it
  expect_lt(cr[["sd"]], 24.5)
})

test_that("the same declaration gives the same fit whoever built the population", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  rng  <- list(WT = c(46, 118))
  pops <- list(
    admPopulation(WT = c(mean = 75, sd = 16)),
    suppressWarnings(covDist(WT = c(mean = 75, sd = 16), dist = "lnorm")),
    list(WT = list(mean = 75, sd = 16, dist = "lnorm")))
  got <- lapply(pops, function(p) .rr_nodes(.rr_mat(.rr_fitwt, p, range = rng), "WT"))
  for (g in got) expect_equal(g[c("mean", "sd")], c(mean = 75, sd = 16),
                              tolerance = 2e-3)
  expect_equal(got[[2L]], got[[1L]], tolerance = 1e-8)
  expect_equal(got[[3L]], got[[1L]], tolerance = 1e-8)
})

test_that("a source integrated over the covariate keeps them too", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  m <- .rr_mat(.rr_none, admPopulation(WT = c(mean = 75, sd = 16)),
               range = list(WT = c(46, 118)))
  expect_length(m, 1L)
  got <- .rr_margin(m[[1L]][["cov_dist"]], "WT")
  expect_gte(got[["lo"]], 46); expect_lte(got[["hi"]], 118)
  expect_equal(got[["mean"]], 75, tolerance = 1e-3)
  expect_equal(got[["sd"]],   16, tolerance = 2e-3)
})

test_that("dose bands partition the enrolled range", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  m <- .rr_mat(.rr_none, admPopulation(WT = c(mean = 75, sd = 16)),
               range = list(WT = c(46, 118)),
               dose = doseBands(WT, breaks = 70, amt = c(100, 200)))
  n <- vapply(m, `[[`, 1, "n")
  expect_equal(sum(n), 100, tolerance = 1e-6)
  u <- (seq_len(20000L) - 0.5) / 20000L
  x <- unlist(lapply(m, function(s) admixr2:::.admCovQuantile(
    admixr2:::.admCovDistCanon(s[["cov_dist"]])[["WT"]], u)))
  w  <- rep(n / sum(n), each = length(u)) / length(u)
  mu <- sum(w * x)
  expect_equal(mu, 75, tolerance = 1e-3)
  expect_equal(sqrt(sum(w * (x - mu)^2)), 16, tolerance = 2e-3)
})

test_that("a dose function is checked at the nodes the fit uses", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  s <- .rr_study(.rr_none, admPopulation(WT = c(mean = 75, sd = 16)),
                 range = list(WT = c(50, 110)), dose = function(WT) 2 * WT,
                 strata_nodes = 5L)
  at_build <- sort(vapply(s[[".dose_strata"]]$strata, function(k) k$cov$WT, 1))
  m <- suppressMessages(admixr2:::.admMaterialise(admStudies(a = s)))
  at_fit <- sort(unname(vapply(m, function(k) k[["cov"]][["WT"]], 1)))
  expect_equal(at_fit, at_build, tolerance = 1e-10)
  expect_true(all(at_fit > 50 & at_fit < 110))
})

test_that("a range the population cannot have is refused when the study is written", {
  skip_if_not_installed("rxode2")
  expect_error(.rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                         range = list(WT = c(60, 90))),
               "no lognormal distribution inside its `range`")
  expect_error(.rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                         range = list(WT = c(60, 90))),
               "subgroup = list\\(WT = c\\(60, 90\\)\\)")
  # the same span as a subgroup is a different, legitimate statement
  expect_s3_class(.rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                            subgroup = list(WT = c(60, 90))), "admStudy")
  # one covariate cannot be both
  expect_error(.rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                         range = list(WT = c(46, 118)),
                         subgroup = list(WT = c(60, 90))),
               "has both a `range` and a `subgroup`")
  expect_error(.rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                         range = list(WT = c(118, 46))),
               "must be two increasing values")
})

test_that("print() shows both spans and what holds inside the range", {
  skip_if_not_installed("rxode2")
  out <- function(...) paste(utils::capture.output(print(.rr_study(...))),
                             collapse = "\n")
  o <- out(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)), range = c(46, 118))
  expect_match(o, "enrolled +WT 46 - 118; its reported mean and sd hold inside")
  # an unnamed list is the same range
  o <- out(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)), range = list(46, 118))
  expect_match(o, "enrolled +WT 46 - 118; its reported mean and sd hold inside")
  p <- .rr_ln(75, 16)
  o <- out(.rr_fitwt, admPopulation(WT = c(meanlog = p[1L], sdlog = p[2L])),
           range = list(WT = c(46, 118)))
  expect_match(o, "enrolled +WT 46 - 118\n")
  expect_no_match(o, "hold inside")
  o <- out(.rr_fit, .rr_pop2(), range = list(WT = c(46, 118)),
           subgroup = list(CRCL = c(30, 60)))
  expect_match(o, "subgroup +CRCL 30 - 60; the part of the declared population")
})

# -- cases raised in review --------------------------------------------------

test_that("a mean near either end of the range is solved, from the right tail", {
  rm <- admixr2:::.admCovRematch
  w  <- c(centre = "mean", spread = "sd")
  lo <- rm("normal", 50, 3.9, c(46, 118), w)
  hi <- rm("normal", 114, 3.9, c(46, 118), w)
  expect_false(is.null(lo)); expect_false(is.null(hi))
  # the two problems are mirror images about the middle of the range
  expect_equal(lo$m - 82, -(hi$m - 82), tolerance = 1e-6)
  expect_equal(lo$s, hi$s, tolerance = 1e-6)
  for (f in list(list(lo, 50), list(hi, 114))) {
    r <- .rr_ref("normal", f[[1L]]$m, f[[1L]]$s, c(46, 118))
    expect_equal(r$mean, f[[2L]], tolerance = 1e-6)
    expect_equal(r$sd, 3.9, tolerance = 1e-6)
  }
  # and the margin built from it holds them, with almost no parent mass inside
  pop <- suppressWarnings(admPopulation(WT = c(mean = 114, sd = 3.9), dist = "normal"))
  m <- .rr_margin(admixr2:::.admCovEnrol(pop, list(WT = c(46, 118)), "s"), "WT")
  expect_equal(m[["mean"]], 114, tolerance = 1e-4)
  expect_equal(m[["sd"]], 3.9, tolerance = 1e-3)
  expect_lte(m[["hi"]], 118)
})

test_that("the record of what was reported follows the margin it was read from", {
  pop <- admPopulation(WT = c(mean = 75, sd = 16))
  pop$WT <- list(meanlog = log(70), sdlog = 0.3)       # now a stated distribution
  ref <- .rr_ref("lnorm", log(70), 0.3, c(46, 118))
  m <- .rr_margin(admixr2:::.admCovEnrol(pop, list(WT = c(46, 118)), "s"), "WT")
  expect_equal(m[["mean"]], ref$mean, tolerance = 1e-4)
  expect_equal(m[["sd"]],   ref$sd,   tolerance = 1e-3)
  # a baseline table given as a data frame, and names in any case, are reports
  for (p in list(
    suppressWarnings(covDist(data.frame(covariate = "WT", mean = 75, sd = 16,
                                        dist = "lnorm"))),
    suppressWarnings(covDist(WT = c(Mean = 75, SD = 16), dist = "lnorm")))) {
    m <- .rr_margin(admixr2:::.admCovEnrol(p, list(WT = c(46, 118)), "s"), "WT")
    expect_equal(m[["mean"]], 75, tolerance = 1e-4)
    expect_equal(m[["sd"]],   16, tolerance = 1e-3)
  }
})

test_that("an enrolled margin is not enrolled twice", {
  pop <- admPopulation(WT = c(mean = 75, sd = 16))
  one <- admixr2:::.admCovEnrol(pop, list(WT = c(46, 118)), "s")
  two <- admixr2:::.admCovEnrol(one, list(WT = c(46, 118)), "s")
  expect_identical(two, one)
  # its distribution function is exact, which the dose bands divide n by
  F <- admixr2:::.admCovCdfOf(admixr2:::.admCovDistCanon(one)$WT)
  expect_equal(F(c(46, 118)), c(0, 1))
  q <- admixr2:::.admCovQuantile(admixr2:::.admCovDistCanon(one)$WT, c(.1, .5, .9))
  expect_equal(F(q), c(.1, .5, .9), tolerance = 1e-10)
})

test_that("dose bands outside the enrolled range hold nobody and are skipped", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  m <- .rr_mat(.rr_none, admPopulation(CRCL = c(mean = 80, sd = 20)),
               range = list(CRCL = c(45, 140)),
               dose = doseBands(CRCL, breaks = c(20, 30, 60),
                                amt = c(50, 100, 200, 300)))
  expect_setequal(names(m), c("a_CRCLb3", "a_CRCLb4"))
  expect_equal(sum(vapply(m, `[[`, 1, "n")), 100, tolerance = 1e-8)
  # a band the range only clips keeps its share, measured inside the range
  m2 <- .rr_mat(.rr_none, admPopulation(CRCL = c(mean = 80, sd = 20)),
                range = list(CRCL = c(45, 140)),
                dose = doseBands(CRCL, breaks = c(30, 60), amt = c(100, 200, 300)))
  expect_setequal(names(m2), c("a_CRCLb2", "a_CRCLb3"))
  expect_equal(unname(vapply(m2, `[[`, 1, "n")), unname(vapply(m, `[[`, 1, "n")),
               tolerance = 1e-8)
})

test_that("`subgroup` is checked when the study is written, and excludes `range`", {
  skip_if_not_installed("rxode2")
  pop <- admPopulation(WT = c(mean = 75, sd = 16))
  expect_error(.rr_study(.rr_fitwt, pop, subgroup = list(AGE = c(18, 65))),
               "`subgroup` names covariate.s. .AGE. that `population` does not declare")
  expect_error(.rr_study(.rr_fitwt, pop, subgroup = list(WT = c(90, 60))),
               "`subgroup` for .WT. must be two increasing values")
  # the short form names the same covariate as the range does
  expect_error(.rr_study(.rr_fitwt, pop, range = list(WT = c(46, 118)),
                         subgroup = c(60, 90)),
               "has both a `range` and a `subgroup`")
})

test_that("the covariate panel reads each covariate's own span", {
  skip_if_not_installed("rxode2")
  s <- .rr_study(.rr_fit, .rr_pop2(), range = list(WT = c(46, 118)),
                 subgroup = list(CRCL = c(30, 60)))
  expect_equal(admixr2:::.admCovSourceRange(s, "WT"), c(46, 118))
  expect_equal(admixr2:::.admCovSourceRange(s, "CRCL"), c(30, 60))
})

test_that("a study written before `range` bounded the population is bounded at the fit", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  s <- .rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                 range = list(WT = c(46, 118)))
  s$population <- admPopulation(WT = c(mean = 75, sd = 16))   # as an old object has it
  m <- suppressMessages(admixr2:::.admMaterialise(admStudies(a = s)))
  x <- vapply(m, function(k) k[["cov"]][["WT"]], 1)
  expect_true(all(x > 46 & x < 118))
  got <- .rr_nodes(m, "WT")
  expect_equal(got[["mean"]], 75, tolerance = 1e-3)
  expect_equal(got[["sd"]],   16, tolerance = 2e-3)
})

test_that("a population bounded to one range is not silently reused for another", {
  skip_if_not_installed("rxode2")
  s1 <- .rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                  range = list(WT = c(46, 118)))
  # the same span again is the same study
  s2 <- .rr_study(.rr_fitwt, s1$population, range = list(WT = c(46, 118)))
  expect_identical(s2$population, s1$population)
  expect_error(.rr_study(.rr_fitwt, s1$population, range = list(WT = c(60, 90))),
               "already bounds .WT. to the range c.46, 118.")
})

test_that("print() claims a reported mean and SD only where they were kept", {
  skip_if_not_installed("rxode2")
  p <- admPopulation(WT = c(mean = 75, sd = 16))
  p$WT <- list(meanlog = log(70), sdlog = 0.3)
  o <- paste(utils::capture.output(print(
    .rr_study(.rr_fitwt, p, range = list(WT = c(46, 118))))), collapse = "\n")
  expect_match(o, "enrolled +WT 46 - 118\n")
  expect_no_match(o, "hold inside")
})

test_that("ranges that describe no patients are refused in the user's terms", {
  skip_if_not_installed("rxode2")
  pop <- admPopulation(WT = c(mean = 75, sd = 16), SEX = c(male = 0.5))
  expect_error(.rr_study(.rr_fitwt, pop, range = list(SEX = c(2, 3))),
               "`range` for .SEX. excludes every level")
  expect_error(.rr_study(.rr_fitwt, pop, range = list(WT = c(-10, -5))),
               "lies at or below zero")
  # levels inside their range leave the population as it was
  expect_identical(.rr_study(.rr_fitwt, pop, range = list(SEX = c(0, 1)))$population,
                   .rr_study(.rr_fitwt, pop)$population)
})

test_that("`subgroup` needs a population and a readable form when the study is written", {
  skip_if_not_installed("rxode2")
  expect_error(admStudy(model = .rr_fitwt, n = 100, dose = 200, times = c(1, 4),
                        subgroup = list(WT = c(50, 90))),
               "there is no `population`")
  expect_error(.rr_study(.rr_fit, .rr_pop2(), subgroup = c(WT = 52, CRCL = 118)),
               "`subgroup` names covariate.s. .* but is not a list")
})

test_that("a digitised study takes a `range`: it bounds the population it is integrated over", {
  s <- admStudy(E = c(3, 2, 1), sd = c(1, 1, 1), n = 40, dose = 200,
                times = c(1, 4, 12), label = "d",
                population = admPopulation(WT = c(mean = 75, sd = 16)),
                range = list(WT = c(46, 118)))
  m <- .rr_margin(s$population, "WT")
  expect_gte(m[["lo"]], 46); expect_lte(m[["hi"]], 118)
  expect_equal(m[["mean"]], 75, tolerance = 1e-4)
  expect_equal(m[["sd"]],   16, tolerance = 1e-3)
  g <- admixr2:::.admMaterialise(admStudies(d = s))
  expect_identical(g$d[["cov_dist"]], s$population)
  # a subgroup still needs a model to cut
  expect_error(admStudy(E = c(3, 2, 1), sd = c(1, 1, 1), n = 40, dose = 200,
                        times = c(1, 4, 12),
                        population = admPopulation(WT = c(mean = 75, sd = 16)),
                        subgroup = list(WT = c(46, 118))),
               "digitised data cannot take .subgroup.")
})

test_that("an old study with a short-form range and dose bands still materialises", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  s <- .rr_study(.rr_fitwt, admPopulation(WT = c(mean = 75, sd = 16)),
                 range = c(46, 118),
                 dose = doseBands(WT, breaks = 70, amt = c(100, 200)))
  s$population <- admPopulation(WT = c(mean = 75, sd = 16))   # unbounded, as saved
  s$range <- c(46, 118)                                        # and unresolved
  m <- suppressWarnings(suppressMessages(admixr2:::.admMaterialise(admStudies(a = s))))
  expect_equal(sum(vapply(m, `[[`, 1, "n")), 100, tolerance = 1e-6)
  x <- vapply(m, function(k) k[["cov"]][["WT"]], 1)
  expect_true(all(x > 46 & x < 118))
})
