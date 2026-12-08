# Dependence between covariates for a source given as a model (#174).
#
# A source's moments are generated from its model, so they hold the dependence
# that model can express. Whether a declared correlation with an omitted
# covariate is used is decided from the two models; these tests pin each branch
# of that decision, and then that the decision is the right one, by comparing
# the source's moments with the analysis model's at the true parameters.

.sd_rho <- 0.45; .sd_sw <- 0.18; .sd_sc <- 0.30
.sd_mw <- log(80); .sd_mc <- log(75)
.sd_pop <- function(rho = .sd_rho, ...)
  admPopulation(WT = c(meanlog = .sd_mw, sdlog = .sd_sw),
                CRCL = c(meanlog = .sd_mc, sdlog = .sd_sc),
                cor = c(WT.CRCL = rho), ...)

# One-compartment models that differ only in the two parameter lines and the
# initial estimates, so each case states exactly what it changes.
.sd_model <- function(cl, v, ini, more = "") {
  rxode2::rxode2(eval(parse(text = sprintf("function() {
    ini({ %s
          add.err <- 0.08 })
    model({
      %s
      cl <- %s
      v  <- %s
      d/dt(central) <- -(cl / v) * central
      cp <- central / v
      cp ~ add(add.err)
    })}", ini, more, cl, v))))
}
.sd_ini <- function(th, om = "eta.cl ~ 0.05; eta.v ~ 0.04")
  paste0(paste(sprintf("%s <- %.15g", names(th), th), collapse = "; "), "; ", om)

.sd_true <- c(tcl = log(5), tv = log(50), bcrcl = 0.6, bwt = 1)
# analysis models: weight on V, and weight on CL beside creatinine clearance
.sd_ana_v  <- function() .sd_model(
  "exp(tcl + eta.cl) * (CRCL / 90)^bcrcl", "exp(tv + eta.v) * (WT / 70)^bwt",
  .sd_ini(.sd_true))
.sd_ana_cl <- function() .sd_model(
  "exp(tcl + eta.cl) * (CRCL / 90)^bcrcl * (WT / 70)^bwt", "exp(tv + eta.v)",
  .sd_ini(.sd_true))
# sources
.sd_src_crcl <- function(th = c(tcl = log(5), tv = log(50), bcrcl = 0.6),
                         om = "eta.cl ~ 0.05; eta.v ~ 0.04")
  .sd_model("exp(tcl + eta.cl) * (CRCL / 90)^bcrcl", "exp(tv + eta.v)",
            .sd_ini(th, om))
.sd_src_none <- function(th = c(tcl = log(5), tv = log(50)),
                         om = "eta.cl ~ 0.05; eta.v ~ 0.04")
  .sd_model("exp(tcl + eta.cl)", "exp(tv + eta.v)", .sd_ini(th, om))

.sd_study <- function(src, pop = .sd_pop(), ...)
  admStudy(model = src, population = pop, n = 50, dose = 200,
           times = c(0.5, 1, 2, 4, 8, 12, 24), label = "A", ...)
.sd_action <- function(src, ana, ...)
  admixr2:::.admSourceDependence(.sd_study(src, ...), ana)$pairs$action

test_that("the dependence is dropped exactly where the source's model cannot carry it", {
  skip_if_not_installed("rxode2")
  # weight acts on V; the source estimates creatinine clearance on CL only
  expect_identical(.sd_action(.sd_src_crcl(), .sd_ana_v()), "dropped")
  # weight acts on CL, where the source's estimated coefficient absorbed it
  expect_identical(.sd_action(.sd_src_crcl(), .sd_ana_cl()), "carried")
  # both omitted: the same parameter carries it, two parameters do not ...
  expect_identical(.sd_action(.sd_src_none(), .sd_ana_cl()), "carried")
  expect_identical(.sd_action(.sd_src_none(), .sd_ana_v()),  "dropped")
  # ... unless the source's omega joins their random effects
  blk <- .sd_src_none(om = "eta.cl + eta.v ~ c(0.05, 0.01, 0.04)")
  expect_identical(.sd_action(blk, .sd_ana_v()), "carried")
})

test_that("a coefficient the source ASSERTS absorbed nothing", {
  skip_if_not_installed("rxode2")
  ana <- .sd_model("exp(tcl + eta.cl) * (WT / 70)^0.75 * (CRCL / 90)^bcrcl",
                   "exp(tv + eta.v)", .sd_ini(.sd_true[c("tcl", "tv", "bcrcl")]))
  src <- .sd_model("exp(tcl + eta.cl) * (WT / 70)^0.75", "exp(tv + eta.v)",
                   .sd_ini(.sd_true[c("tcl", "tv")]))
  expect_identical(.sd_action(src, ana), "dropped")
})

test_that("where a covariate acts is found by running the model, not reading it", {
  skip_if_not_installed("rxode2")
  # a derived parameter moves with weight and is not where weight acts
  ana <- .sd_model("exp(tcl + eta.cl) * (CRCL / 90)^bcrcl",
                   "exp(tv + eta.v) * (WT / 70)^bwt", .sd_ini(.sd_true),
                   more = "")
  src <- rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      cl <- exp(tcl + eta.cl) * (CRCL / 90)^bcrcl
      v  <- exp(tv + eta.v)
      ke <- cl / v
      d/dt(central) <- -ke * central
      cp <- central / v
      cp ~ add(add.err)
    })
  })
  ana_ke <- rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6; bwt <- 1
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      cl <- exp(tcl + eta.cl) * (CRCL / 90)^bcrcl
      v  <- exp(tv + eta.v) * (WT / 70)^bwt
      ke <- cl / v
      d/dt(central) <- -ke * central
      cp <- central / v
      cp ~ add(add.err)
    })
  })
  expect_identical(.sd_action(src, ana_ke), "dropped")
  # a chain of assignments: the eta on one line, the covariate on the next
  chain <- rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      cl0 <- exp(tcl + eta.cl)
      cl  <- cl0 * (CRCL / 90)^bcrcl
      v   <- exp(tv + eta.v)
      d/dt(central) <- -(cl / v) * central
      cp <- central / v
      cp ~ add(add.err)
    })
  })
  expect_identical(.sd_action(chain, .sd_ana_cl()), "carried")
  expect_identical(.sd_action(chain, .sd_ana_v()),  "dropped")
  # a coefficient that starts at zero still shows where its covariate acts
  th0 <- .sd_true; th0[["bwt"]] <- 0
  ana0 <- .sd_model("exp(tcl + eta.cl) * (CRCL / 90)^bcrcl",
                    "exp(tv + eta.v) * (WT / 70)^bwt", .sd_ini(th0))
  expect_identical(.sd_action(.sd_src_crcl(), ana0), "dropped")
  # and a covariate whose median is the model's reference value
  popr <- admPopulation(WT = c(meanlog = log(70), sdlog = .sd_sw),
                        CRCL = c(meanlog = log(90), sdlog = .sd_sc),
                        cor = c(WT.CRCL = .sd_rho))
  expect_identical(.sd_action(.sd_src_crcl(), .sd_ana_cl(), pop = popr), "carried")
})

test_that("what cannot be decided is kept as declared, and says why", {
  skip_if_not_installed("rxode2")
  # the two models share no parameter name
  ana <- rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6; bwt <- 1
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      CLi <- exp(tcl + eta.cl) * (CRCL / 90)^bcrcl
      Vi  <- exp(tv + eta.v) * (WT / 70)^bwt
      d/dt(central) <- -(CLi / Vi) * central
      cp <- central / Vi
      cp ~ add(add.err)
    })
  })
  d <- admixr2:::.admSourceDependence(.sd_study(.sd_src_crcl()), ana)
  expect_identical(d$pairs$action, "kept")
  expect_match(d$pairs$why, "which this source's model does not have")
  expect_identical(d$population, .sd_pop())
  # weight on two parameters, one of which the source names differently: the
  # shared one alone must not decide it
  two <- rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6; bwt <- 1
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      cl <- exp(tcl + eta.cl) * (CRCL / 90)^bcrcl * (WT / 70)^0.75
      vc <- exp(tv + eta.v) * (WT / 70)^bwt
      d/dt(central) <- -(cl / vc) * central
      cp <- central / vc
      cp ~ add(add.err)
    })
  })
  d <- admixr2:::.admSourceDependence(.sd_study(.sd_src_crcl()), two)
  expect_identical(d$pairs$action, "kept")
  expect_match(d$pairs$why, "'vc'")
  # a covariate read inside a branch is not followed, and says so
  br <- suppressWarnings(rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6; bwt <- 1
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      cl <- exp(tcl + eta.cl) * (CRCL / 90)^bcrcl
      if (CRCL > 0) {
        v <- exp(tv + eta.v) * (WT / 70)^bwt
      } else {
        v <- exp(tv + eta.v)
      }
      d/dt(central) <- -(cl / v) * central
      cp <- central / v
      cp ~ add(add.err)
    })
  }))
  d <- admixr2:::.admSourceDependence(.sd_study(.sd_src_crcl()), br)
  expect_identical(d$pairs$action, "kept")
  expect_match(d$pairs$why, "inside a branch")
  # weight on both parameters, creatinine clearance estimated on one of them
  both <- .sd_model("exp(tcl + eta.cl) * (CRCL / 90)^bcrcl * (WT / 70)^0.75",
                    "exp(tv + eta.v) * (WT / 70)^bwt", .sd_ini(.sd_true))
  d <- admixr2:::.admSourceDependence(.sd_study(.sd_src_crcl()), both)
  expect_identical(d$pairs$action, "kept")
  expect_match(d$pairs$why, "only some of the parameters")
})

test_that("a subgroup or dose rule keeps the correlation, as a fact about who is in the source", {
  skip_if_not_installed("rxode2")
  # a `range` selects nobody, so the rule applies to it as to any population
  d <- admixr2:::.admSourceDependence(
    .sd_study(.sd_src_crcl(), range = list(CRCL = c(30, 190))), .sd_ana_v())
  expect_identical(d$pairs$action, "dropped")
  expect_equal(d$population[["latentR"]][1, 2], 0)
  d <- admixr2:::.admSourceDependence(
    .sd_study(.sd_src_crcl(), subgroup = list(CRCL = c(40, 140))), .sd_ana_v())
  expect_identical(d$pairs$action, "declared")
  expect_identical(d$population, .sd_pop())
  # reported as information: there is nothing for the user to change
  expect_message(admixr2:::.admDepReport(list(A = d$pairs)), "Used as declared")
  expect_no_warning(suppressMessages(admixr2:::.admDepReport(list(A = d$pairs))))
})

test_that("a typical value and its random effect on separate lines are one parameter", {
  skip_if_not_installed("rxode2")
  # analysis: both covariates on the typical value; source: CRCL beside the eta
  ana <- rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6; bwt <- 1
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      tvcl <- exp(tcl) * (WT / 70)^bwt * (CRCL / 90)^bcrcl
      cl   <- tvcl * exp(eta.cl)
      tvv  <- exp(tv)
      v    <- tvv * exp(eta.v)
      d/dt(central) <- -(cl / v) * central
      cp <- central / v
      cp ~ add(add.err)
    })
  })
  staged <- function(om) rxode2::rxode2(eval(parse(text = sprintf("function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6
          %s; add.err <- 0.08 })
    model({
      tvcl <- exp(tcl)
      cl   <- tvcl * (CRCL / 90)^bcrcl * exp(eta.cl)
      tvv  <- exp(tv)
      v    <- tvv * exp(eta.v)
      d/dt(central) <- -(cl / v) * central
      cp <- central / v
      cp ~ add(add.err)
    })}", om))))
  expect_identical(.sd_action(staged("eta.cl ~ 0.05; eta.v ~ 0.04"), ana), "carried")
  # weight on the typical volume instead: a different parameter
  ana_v <- rxode2::rxode2(function() {
    ini({ tcl <- log(5); tv <- log(50); bcrcl <- 0.6; bwt <- 1
          eta.cl ~ 0.05; eta.v ~ 0.04; add.err <- 0.08 })
    model({
      tvcl <- exp(tcl) * (CRCL / 90)^bcrcl
      cl   <- tvcl * exp(eta.cl)
      tvv  <- exp(tv) * (WT / 70)^bwt
      v    <- tvv * exp(eta.v)
      d/dt(central) <- -(cl / v) * central
      cp <- central / v
      cp ~ add(add.err)
    })
  })
  expect_identical(.sd_action(staged("eta.cl ~ 0.05; eta.v ~ 0.04"), ana_v), "dropped")
  # both omitted, staged, and the source's omega joins the two random effects
  none <- function(om) rxode2::rxode2(eval(parse(text = sprintf("function() {
    ini({ tcl <- log(5); tv <- log(50)
          %s; add.err <- 0.08 })
    model({
      tvcl <- exp(tcl)
      cl   <- tvcl * exp(eta.cl)
      tvv  <- exp(tv)
      v    <- tvv * exp(eta.v)
      d/dt(central) <- -(cl / v) * central
      cp <- central / v
      cp ~ add(add.err)
    })}", om))))
  expect_identical(.sd_action(none("eta.cl + eta.v ~ c(0.05, 0.01, 0.04)"), ana_v),
                   "carried")
  expect_identical(.sd_action(none("eta.cl ~ 0.05; eta.v ~ 0.04"), ana_v), "dropped")
})

test_that("only the correlations the model does not carry are set to zero", {
  skip_if_not_installed("rxode2")
  pop3 <- admPopulation(WT = c(meanlog = .sd_mw, sdlog = .sd_sw),
                        CRCL = c(meanlog = .sd_mc, sdlog = .sd_sc),
                        AGE = c(meanlog = log(50), sdlog = 0.2),
                        cor = c(WT.CRCL = 0.45, CRCL.AGE = -0.3, WT.AGE = 0.1))
  d <- admixr2:::.admSourceDependence(.sd_study(.sd_src_crcl(), pop = pop3), .sd_ana_v())
  R <- d$population[["latentR"]]
  # WT-CRCL is dropped; AGE is read by neither model, so its pairs are not touched
  expect_equal(R[1, 2], 0)
  expect_equal(R[2, 3], -0.3)
  expect_equal(R[1, 3], 0.1)
  expect_identical(nrow(d$pairs), 1L)
  expect_s3_class(d$population, class(pop3)[1L])
  # nothing to decide: no omitted covariate, no correlation, no model
  full <- .sd_ana_v()
  expect_null(admixr2:::.admSourceDependence(.sd_study(full), full))
  expect_null(admixr2:::.admSourceDependence(.sd_study(.sd_src_crcl(), pop = .sd_pop(0)),
                                   .sd_ana_v()))
  dig <- admStudy(E = c(3, 2, 1), sd = c(1, 1, 1), n = 50, dose = 200,
                  times = c(1, 4, 12), population = .sd_pop(), label = "d")
  expect_null(admixr2:::.admSourceDependence(dig, .sd_ana_v()))
  expect_null(admixr2:::.admSourceDependence(.sd_study(.sd_src_crcl()), NULL))
})

test_that("print(studies, model = ) shows the decision before the fit", {
  skip_if_not_installed("rxode2")
  st  <- admStudies(A = .sd_study(.sd_src_crcl()))
  out <- paste(utils::capture.output(print(st, model = .sd_ana_v())),
               collapse = "\n")
  expect_match(out, "set to zero +A: WT-CRCL \\(0.45\\)")
  out <- paste(utils::capture.output(print(st, model = .sd_ana_cl())),
               collapse = "\n")
  expect_match(out, "used +A: WT-CRCL \\(0.45\\)")
  # without the analysis model there is nothing to decide by, and it says so
  out <- paste(utils::capture.output(print(st)), collapse = "\n")
  expect_match(out, "print\\(studies, model = ")
  # ... but only when an OMITTED covariate is the correlated one
  pop3 <- admPopulation(WT = c(meanlog = .sd_mw, sdlog = .sd_sw),
                        CRCL = c(meanlog = .sd_mc, sdlog = .sd_sc),
                        AGE = c(meanlog = log(50), sdlog = 0.2),
                        cor = c(WT.CRCL = 0.45))
  st3 <- admStudies(A = .sd_study(.sd_ana_v(), pop = pop3))
  out <- paste(utils::capture.output(print(st3)), collapse = "\n")
  expect_no_match(out, "print\\(studies, model = ")
})

test_that("the covariate panel's legend labels follow the kinds that are drawn", {
  skip_if_not_installed("ggplot2")
  for (k in list(character(0), "marginal", "conditional",
                 c("marginal", "conditional"))) {
    sc <- admixr2:::.admCovPanelStyle(c(a = "black"), k)[[2L]]
    br <- intersect(c("marginal", "conditional"), k)
    expect_length(sc$labels(br), length(br))
  }
  expect_identical(
    admixr2:::.admCovPanelStyle(c(a = "black"), "marginal")[[2L]]$labels("marginal"),
    "integrated over its distribution")
})

# The decision is the right one: at the true parameters, the analysis model
# integrated over the source's population reproduces the source's moments.
.sd_gap <- function(src, ana, pop = .sd_pop()) {
  st <- admStudies(A = .sd_study(src, pop = pop))
  m  <- suppressWarnings(admixr2:::.admMaterialise(
    st, analysis_covs = admixr2:::.admAllCovs(ana, NULL), analysis_ui = ana))
  sp <- lapply(m, function(s)
    s[intersect(c("times", "ev", "n", "cov", "cov_dist"), names(s))])
  p  <- suppressWarnings(suppressMessages(
    datagen(sp, model = ana, control = datagenControl(method = "gh"))))
  max(mapply(function(x, y)
    max(abs(diag(as.matrix(x$V)) - diag(as.matrix(y$V))) / diag(as.matrix(y$V))),
    p, m))
}

test_that("the fit reproduces a source's moments with the declared correlation", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  k <- .sd_true[["bwt"]] * .sd_rho * .sd_sw / .sd_sc
  # weight on V, omitted by the source: its random effect on V absorbed it
  srcA <- .sd_src_crcl(
    th = c(tcl = log(5), tv = log(50) + (.sd_mw - log(70)), bcrcl = 0.6),
    om = sprintf("eta.cl ~ 0.05; eta.v ~ %.15g", 0.04 + .sd_sw^2))
  expect_message(gA <- .sd_gap(srcA, .sd_ana_v()),
                 "set to zero for the source: A: WT-CRCL")
  expect_lt(gA, 1e-3)
  # weight on CL, omitted by the source: its coefficient of creatinine
  # clearance absorbed the slope, and the declared correlation is what it holds
  srcB <- .sd_src_crcl(
    th = c(tcl = log(5) + (.sd_mw - log(70)) + k * (log(90) - .sd_mc),
           tv = log(50), bcrcl = 0.6 + k),
    om = sprintf("eta.cl ~ %.15g; eta.v ~ 0.04",
                 0.05 + .sd_sw^2 * (1 - .sd_rho^2)))
  msgB <- testthat::capture_messages(gB <- .sd_gap(srcB, .sd_ana_cl()))
  expect_false(any(grepl("set to zero", msgB)))
  expect_lt(gB, 1e-3)
  # the same source scored against the wrong dependence is far off: this is
  # the size of the error the rule removes
  expect_gt(.sd_gap(srcB, .sd_ana_cl(), pop = .sd_pop(0)), 0.5)
})

test_that("an undecided correlation is warned about in the fit", {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  both <- .sd_model("exp(tcl + eta.cl) * (CRCL / 90)^bcrcl * (WT / 70)^0.75",
                    "exp(tv + eta.v) * (WT / 70)^bwt", .sd_ini(.sd_true))
  st <- admStudies(A = .sd_study(.sd_src_crcl()))
  w <- testthat::capture_warnings(admixr2:::.admMaterialise(
    st, analysis_covs = admixr2:::.admAllCovs(both, NULL), analysis_ui = both))
  expect_true(any(grepl("was kept, without knowing that the model carries it",
                        w)))
})
