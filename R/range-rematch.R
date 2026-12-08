# The span a source ENROLLED, and a covariate declared by what a baseline
# table reports.
#
# `range` and `subgroup` are two different facts about a source.
#
#   range      the span of the patients `population` describes. A baseline
#              table gives THEIR centre and spread, so those numbers already
#              reflect the range and must hold inside it. The margin becomes
#              the truncation, to the range, of the parent whose truncation
#              has the reported centre and spread: two equations in the
#              parent's location and scale. Nobody was selected, so the other
#              covariates keep their declared margins -- the truncated margin
#              enters the copula through its own uniform.
#   subgroup   the source is the part of the declared population inside the
#              span. The declared numbers describe MORE patients than the
#              source has, so the margin is truncated as it stands and the
#              correlated covariates are conditioned on the span (#170).
#
# Truncating the distribution fitted to a baseline table narrows it a second
# time: mean 75, SD 16 (lognormal) with the range 46-118 came out at mean
# 74.8, SD 14.6. The covariate's spread is what a source's variance says about
# its effect, so the loss went into the coefficient or the random effect.
#
# What counts as reported is what the population was given: a `mean` or
# `median` with an `sd`, `cv` or `iqr`. A margin given by `meanlog`/`sdlog`, a
# `quantile` function, levels or `data`, and a spread guessed from a min-max,
# state the distribution itself; under `range` such a margin is truncated as
# it stands, still through its own uniform.

# What a covariate entry reports, in the terms .admPopSpec() honours it; NULL
# when it states the distribution itself. Names are matched as
# .admCovSpecFromVec() matches them, without regard to case.
.admPopReported <- function(v) {
  if (is.function(v)) return(NULL)
  if (is.list(v) && (!is.null(v$quantile) || !is.null(v$values))) return(NULL)
  n <- tolower(names(unlist(v)))
  if (!length(n) || all(c("meanlog", "sdlog") %in% n)) return(NULL)
  centre <- if ("mean" %in% n) "mean" else if ("median" %in% n) "median"
            else return(NULL)
  # a min-max turned into an sd by range/4 is a rule of thumb, not a report
  spread <- if ("sd" %in% n) "sd"
            # a cv beside a mean IS an sd; beside a median it is honoured as a cv
            else if ("cv" %in% n) (if (identical(centre, "mean")) "sd" else "cv")
            else if (any(grepl("^iqr[0-9]*$", n))) "iqr"
            else return(NULL)
  c(centre = centre, spread = spread)
}

# The location and scale a lognormal or normal margin is written with.
.admCovParent <- function(sp) {
  if (!is.list(sp)) return(NULL)
  if (!is.null(sp[["meanlog"]]))
    list(fam = "lnorm", m = sp[["meanlog"]], s = sp[["sdlog"]])
  else if (!is.null(sp[["mu"]]) && !is.null(sp[["sd"]]))
    list(fam = "normal", m = sp[["mu"]], s = sp[["sd"]])
}

# Tie each record of what was reported to the margin it was read from. The
# record lives beside the margins, so `pop$WT <- ...` would otherwise leave a
# stale claim on a margin that now states its own distribution.
.admReportedStamp <- function(rep, cd) {
  for (cv in names(rep)) {
    p <- .admCovParent(cd[[cv]])
    if (is.null(p)) rep[[cv]] <- NULL
    else attr(rep[[cv]], "par") <- c(p$m, p$s)
  }
  if (length(rep)) rep else NULL
}
.admReportedFor <- function(rep, cv, parent) {
  w <- rep[[cv]]
  if (is.null(w) || is.null(parent)) return(NULL)
  if (!isTRUE(all.equal(attr(w, "par"), c(parent$m, parent$s), tolerance = 1e-12)))
    return(NULL)
  c(centre = w[["centre"]], spread = w[["spread"]])
}

# P(a < Z < b) for a standard normal, and the quantile of Z given a < Z < b,
# taken from whichever tail keeps the difference away from 1 - 1.
.admTruncZ <- function(al, be) {
  if (al > 0) {
    sa <- stats::pnorm(al, lower.tail = FALSE)
    Z  <- sa - stats::pnorm(be, lower.tail = FALSE)
    list(Z = Z, q = function(u) stats::qnorm(sa - u * Z, lower.tail = FALSE),
         p = function(z) (sa - stats::pnorm(z, lower.tail = FALSE)) / Z)
  } else {
    pa <- stats::pnorm(al)
    Z  <- stats::pnorm(be) - pa
    list(Z = Z, q = function(u) stats::qnorm(pa + u * Z),
         p = function(z) (stats::pnorm(z) - pa) / Z)
  }
}

# Centre and spread of a normal or lognormal margin truncated to `rng`.
# An `iqr` is the ratio of the quartiles for a lognormal and their difference
# for a normal, which is what .admPopSpec() fits each to.
.admCovTruncStat <- function(fam, m, s, rng, what) {
  ln <- identical(fam, "lnorm")
  al <- if (ln) (if (rng[1L] <= 0) -Inf else (log(rng[1L]) - m) / s)
        else (rng[1L] - m) / s
  be <- if (ln) (log(rng[2L]) - m) / s else (rng[2L] - m) / s
  tz <- .admTruncZ(al, be)
  if (!is.finite(tz$Z) || tz$Z <= 0) return(c(NA_real_, NA_real_))
  q <- function(p) { z <- tz$q(p); if (ln) exp(m + s * z) else m + s * z }
  if (ln) {
    mk <- function(k) exp(k * m + k^2 * s^2 / 2) * .admTruncZ(al - k * s, be - k * s)$Z / tz$Z
    mu <- mk(1); sd <- sqrt(max(mk(2) - mu^2, 0))
  } else {
    t0 <- function(x) if (is.finite(x)) x * stats::dnorm(x) else 0
    d  <- (stats::dnorm(al) - stats::dnorm(be)) / tz$Z
    mu <- m + s * d
    sd <- s * sqrt(max(1 + (t0(al) - t0(be)) / tz$Z - d^2, 0))
  }
  c(if (identical(what[["centre"]], "mean")) mu else q(0.5),
    switch(what[["spread"]], sd = sd, cv = sd / mu,
           iqr = if (ln) q(0.75) / q(0.25) else q(0.75) - q(0.25)))
}

# Location and scale of the parent whose truncation to `rng` has the centre and
# spread the UNTRUNCATED (m0, s0) has. NULL when no parent of this shape does.
# Solved in units of the declared scale, so the unit a covariate is measured
# in does not reach the step sizes.
.admCovRematch <- function(fam, m0, s0, rng, what, tol = 1e-9) {
  ln  <- identical(fam, "lnorm")
  tg  <- .admCovTruncStat(fam, m0, s0, c(-Inf, Inf), what)
  par <- function(p) c(m0 + p[1L] * s0, s0 * exp(p[2L]))
  res <- function(p) {
    q <- par(p)
    t <- .admCovTruncStat(fam, q[1L], q[2L], rng, what)
    if (!all(is.finite(t)) || t[2L] <= 0 || (ln && t[1L] <= 0)) return(c(NA, NA))
    c(if (ln) log(t[1L] / tg[1L]) else (t[1L] - tg[1L]) / s0,
      log(t[2L] / tg[2L]))
  }
  p <- c(0, 0); r <- res(p)
  if (anyNA(r)) return(NULL)
  for (it in seq_len(200L)) {
    if (max(abs(r)) < tol) { q <- par(p); return(list(m = q[1L], s = q[2L])) }
    h  <- 1e-6
    J  <- cbind((res(p + c(h, 0)) - r) / h, (res(p + c(0, h)) - r) / h)
    st <- tryCatch(solve(J, -r), error = function(e) NULL)
    if (is.null(st) || !all(is.finite(st))) return(NULL)
    lam <- 1
    repeat {
      pn <- p + lam * st; rn <- res(pn)
      if (!anyNA(rn) && max(abs(rn)) < max(abs(r))) break
      lam <- lam / 2
      if (lam < 1e-8) return(NULL)
    }
    p <- pn; r <- rn
    # a parent that has to become flat inside the range is not a solution
    if (p[2L] > log(1e3)) return(NULL)
  }
  NULL
}

# A study's `range` or `subgroup` as one span per covariate. A named list is
# taken as written; anything else is the short form, which needs exactly one
# covariate the source carries within-study information on to be the span OF.
.admStudySpan <- function(v, one, pop_names, nm, what) {
  if (is.null(v)) return(NULL)
  if (is.list(v) && !is.null(names(v))) return(v)
  # AMBIGUOUS, and read as the short form: `c(WT = 52, CRCL = 118)` put both
  # numbers on one covariate, as lo and hi. `c(lo = , hi = )` still stands.
  .bad_nm <- intersect(names(v) %||% character(0), pop_names)
  if (length(.bad_nm))
    stop("admixr2: study '", nm, "': `", what, "` names covariate(s) ",
         paste(sQuote(.bad_nm), collapse = ", "),
         " but is not a list, so it cannot be read as one range per ",
         "covariate. Give a named LIST, e.g. ", what, " = list(",
         .bad_nm[1L], " = c(52, 118)).", call. = FALSE)
  if (length(one) != 1L)
    stop("admixr2: study '", nm, "': `", what, "` does not say which ",
         "covariate it is the enrolled range of, and this source conditions on ",
         length(one),
         if (length(one)) paste0(" (", paste(sQuote(one), collapse = ", "), ")"),
         ". Give a named list, e.g. ", what, " = list(WT = c(52, 118)).",
         call. = FALSE)
  stats::setNames(list(v), one)
}

# Each span of a resolved `range` or `subgroup` as two increasing numbers on a
# covariate the population declares, or an error that names the argument.
.admStudySpanCheck <- function(sp, pop_names, nm, what) {
  bad <- function(...) stop("admixr2: study '", nm, "': ", ..., call. = FALSE)
  if (!all(names(sp) %in% pop_names))
    bad("`", what, "` names covariate(s) ",
        paste(sQuote(setdiff(names(sp), pop_names)), collapse = ", "),
        " that `population` does not declare.")
  lapply(stats::setNames(names(sp), names(sp)), function(cv) {
    r <- suppressWarnings(as.numeric(unlist(sp[[cv]])))
    if (length(r) != 2L || anyNA(r) || r[1L] >= r[2L])
      bad("`", what, "` for ", sQuote(cv), " must be two increasing values, ",
          "e.g. ", what, " = list(", cv, " = c(52, 118)).")
    r
  })
}

# The covariates of a population that carry an enrolled range already.
.admCovEnrolled <- function(cov_dist)
  Filter(function(cv) is.list(cov_dist[[cv]]) &&
           !is.null(cov_dist[[cv]][[".enrolled"]]), .admCovSpecNames(cov_dist))

# A lognormal or normal parent bounded to `rng`, as a margin of its own. It
# keeps the parent beside it: the projected node design finds its directions
# on the parent, where the latent map is linear.
.admCovEnrolSpec <- function(parent, rng) {
  ln <- identical(parent$fam, "lnorm")
  al <- if (ln) (if (rng[1L] <= 0) -Inf else (log(rng[1L]) - parent$m) / parent$s)
        else (rng[1L] - parent$m) / parent$s
  be <- if (ln) (log(rng[2L]) - parent$m) / parent$s else (rng[2L] - parent$m) / parent$s
  tz <- .admTruncZ(al, be)
  if (!is.finite(tz$Z) || tz$Z <= 0) return(NULL)
  m <- parent$m; s <- parent$s
  list(quantile = function(u) { z <- tz$q(u); if (ln) exp(m + s * z) else m + s * z },
       .cdf = function(x) {
         z <- if (ln) (log(pmax(x, 0)) - m) / s else (x - m) / s
         pmin(pmax(tz$p(pmin(pmax(z, al), be)), 0), 1)
       },
       .enrolled = rng, .parent = parent)
}

# The same population with every enrolled margin put back on its parent.
.admCovUnenrol <- function(cd) {
  for (cv in .admCovEnrolled(cd)) {
    p <- cd[[cv]][[".parent"]]
    if (is.null(p)) next
    cd[[cv]] <- if (identical(p$fam, "lnorm")) list(meanlog = p$m, sdlog = p$s)
                else list(mu = p$m, sd = p$s)
  }
  cd
}

# Give `cov_dist` the margins of the patients a source ENROLLED: each covariate
# in `rng` bounded to its span, with its reported centre and spread holding
# inside it. The bounded margin carries `.enrolled` and no `.band`, so it is an
# ordinary margin from here on: the other covariates are not conditioned on it,
# and nothing asks for its range again. A margin already enrolled is left.
.admCovEnrol <- function(cov_dist, rng, nm = "study",
                         reported = attr(cov_dist, "reported")) {
  if (is.null(rng) || !length(rng) || is.null(cov_dist)) return(cov_dist)
  bad <- function(...) stop("admixr2: study '", nm, "': ", ..., call. = FALSE)
  cd  <- .admCovDistCanon(cov_dist)
  rng <- .admStudySpanCheck(rng, .admCovSpecNames(cd), nm, "range")
  # A margin bounded already stays as it is -- but only to the SAME span. A
  # different one cannot be honoured from here: what the table reported went
  # into the first.
  for (cv in intersect(names(rng), .admCovEnrolled(cd))) {
    was <- cd[[cv]][[".enrolled"]]
    if (!isTRUE(all.equal(as.numeric(was), rng[[cv]])))
      bad("`population` already bounds ", sQuote(cv), " to the range c(",
          signif(was[1L], 4), ", ", signif(was[2L], 4), "), from the study it ",
          "was taken from. Build the population again to give it another.")
  }
  rng <- rng[setdiff(names(rng), .admCovEnrolled(cd))]
  # levels already inside their range need nothing either
  rng <- rng[!vapply(names(rng), function(cv) {
    v <- cd[[cv]][["values"]]
    !is.null(v) && all(as.numeric(v) >= rng[[cv]][1L] & as.numeric(v) <= rng[[cv]][2L])
  }, logical(1))]
  if (!length(rng)) return(cov_dist)
  if (is.function(cd[["joint"]]) && !isTRUE(cd[["jointOwn"]]))
    bad("a `range` cannot be applied to a `population` that supplies its own ",
        "`joint` sampler: the margins are inside the sampler.")
  for (cv in names(rng)) {
    sp <- cd[[cv]]; r <- rng[[cv]]
    if (!is.null(sp[["values"]])) {            # levels: keep those inside
      cd[[cv]] <- tryCatch(.admCovTruncSpec(sp, r, cv),
                           error = function(e) bad("`range` for ", sQuote(cv), " excludes every level it declares."))
      next
    }
    par  <- .admCovParent(sp)
    if (identical(par$fam, "lnorm") && r[2L] <= 0)
      bad("`range` c(", signif(r[1L], 4), ", ", signif(r[2L], 4), ") for ",
          sQuote(cv), " lies at or below zero, where a lognormal covariate has ",
          "no values.")
    what <- .admReportedFor(reported, cv, par)
    if (!is.null(what)) {
      f <- .admCovRematch(par$fam, par$m, par$s, r, what)
      if (is.null(f)) {
        tg <- .admCovTruncStat(par$fam, par$m, par$s, c(-Inf, Inf), what)
        bad("covariate ", sQuote(cv), " is declared with ", what[["centre"]], " ",
            signif(tg[1L], 4), " and a spread that no ",
            if (par$fam == "lnorm") "lognormal" else "normal",
            " distribution inside its `range` c(", signif(r[1L], 4), ", ",
            signif(r[2L], 4), ") has. `range` is the span of the patients ",
            "`population` describes, so the two have to agree: check the range ",
            "and the units. If the source is only PART of the declared ",
            "population, give the span as `subgroup = list(", cv, " = c(",
            signif(r[1L], 4), ", ", signif(r[2L], 4), "))` instead.")
      }
      par$m <- f$m; par$s <- f$s
    }
    new <- if (!is.null(par)) .admCovEnrolSpec(par, r)
           else tryCatch({
             t <- .admCovTruncSpec(sp, r, cv)
             t[[".band"]] <- NULL; t[[".enrolled"]] <- r; t
           }, error = function(e) NULL)
    if (is.null(new))
      bad("`range` c(", signif(r[1L], 4), ", ", signif(r[2L], 4), ") for ",
          sQuote(cv), " holds none of its declared distribution. `range` is ",
          "the span of the patients `population` describes: check the range ",
          "and the units.")
    cd[[cv]] <- new
  }
  out <- .admCovRecanon(cd)
  for (a in setdiff(names(attributes(cov_dist)), c("names", "reported")))
    attr(out, a) <- attr(cov_dist, a)
  reported[names(rng)] <- NULL
  attr(out, "reported") <- if (length(reported)) reported else NULL
  out
}
