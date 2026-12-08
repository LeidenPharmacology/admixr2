# Writing down a published study
# Reserved data columns cannot be covariates; every other column is one.
.ADM_DATA_COLS <- c("ID", "TIME", "DV", "AMT", "EVID", "CMT", "DVID", "MDV",
                    "RATE", "DUR", "SS", "II", "ADDL", "CENS", "LIMIT")

.admPopFromData <- function(data, dist, given) {
  if (!is.data.frame(data)) data <- as.data.frame(data)
  if (nrow(data) < 2L)
    stop("admixr2: `data` needs at least two subjects to describe a population.",
         call. = FALSE)
  given_nms <- names(given)
  nms <- setdiff(names(data), given_nms) # anything stated in `...` wins outright
  bad <- function(nm, ...) stop("admixr2: covariate '", nm, "' ", ...,
                                call. = FALSE)
  binary <- function(p) list(values = c(0, 1), probs = c(1 - p, p))
  # admPopulation() resolves every margin again, and that is the one that speaks.
  spec <- function(v, nm) suppressMessages(suppressWarnings(.admPopSpec(v, nm, dist)))

  # Overridden margins still contribute cohort correlations.
  cont <- Filter(function(nm) {
    v <- data[[nm]]
    is.numeric(v) && all(is.finite(v)) &&
      !all(unique(v) %in% c(0, 1)) &&
      stats::sd(v) >= .Machine$double.eps^0.5 * max(1, abs(mean(v))) &&
      (!identical(dist, "lnorm") || all(v > 0)) &&
      is.null(tryCatch(spec(given[[nm]], nm)[["values"]],
                       error = function(e) TRUE))
  }, intersect(given_nms, names(data)))
  specs <- list()
  missing_msg <- function(nm)
    bad(nm, "has missing or non-finite values. A margin has to describe ",
        "every subject the study reports on -- drop the column, or state ",
        "it yourself.")
  for (nm in nms) {
    v <- data[[nm]]
    # Reject NAs before sort() or factor operations.
    if (anyNA(v)) missing_msg(nm)
    if (is.factor(v) || is.character(v)) {
      lv <- sort(unique(as.character(v)))
      if (length(lv) != 2L)
        bad(nm, "has ", length(lv), " levels. A data frame supplies BINARY ",
            "covariates; give a multi-level one yourself as `", nm,
            " = list(values = ..., probs = ...)`.")
      # The second sorted level maps to 1.
      specs[[nm]] <- binary(mean(as.character(v) == lv[2L]))
      next
    }
    v <- as.numeric(v)
    if (!all(is.finite(v))) missing_msg(nm)
    if (all(unique(v) %in% c(0, 1))) { specs[[nm]] <- binary(mean(v)); next }
    # Constant columns are pinned values, not distributions.
    if (stats::sd(v) < .Machine$double.eps^0.5 * max(1, abs(mean(v))))
      bad(nm, "is CONSTANT at ", signif(v[1L], 6), " in this data frame, so ",
          "it has no distribution to describe. A covariate every subject ",
          "shares is a value the study was reported AT, not a population it ",
          "was reported OVER -- pin it with `at = list(", nm, " = ",
          signif(v[1L], 6), ")` and leave it out of `population`.")
    if (identical(dist, "lnorm") && any(v <= 0))
      bad(nm, "has values at or below zero, which a lognormal margin cannot ",
          "describe. Use `dist = \"normal\"`, or state that margin yourself.")
    specs[[nm]] <- c(mean = mean(v), sd = stats::sd(v))
    cont <- c(cont, nm)
  }

  # Copula correlations use each resolved margin's latent scale.
  resolved <- c(given, specs)
  resolved <- stats::setNames(
    lapply(names(resolved), function(nm) spec(resolved[[nm]], nm)),
    names(resolved))
  tf <- function(nm) {
    v <- data[[nm]]
    if (!is.null(resolved[[nm]][["meanlog"]])) log(v) else v
  }
  rho <- numeric(0)
  if (length(cont) > 1L)
    for (p in asplit(utils::combn(cont, 2L), 2L)) {
      r <- stats::cor(tf(p[1L]), tf(p[2L]))
      if (is.finite(r) && abs(r) > 1e-8) rho[paste(p, collapse = ".")] <- r
    }

  # Report unsupported discrete-continuous correlation in cohort data.
  disc <- intersect(
    names(resolved)[vapply(resolved, function(s) !is.null(s[["values"]]),
                           logical(1))],
    names(data))
  if (length(disc) && length(cont)) {
    lim  <- max(0.1, 3 / sqrt(nrow(data)))
    hit  <- function(d, c) {
      v <- data[[d]]
      if (!is.numeric(v)) v <- as.numeric(factor(v))
      r <- suppressWarnings(stats::cor(v, data[[c]]))
      is.finite(r) && abs(r) > lim
    }
    drop <- outer(disc, cont, Vectorize(hit))
    if (any(drop))
      message("admixr2: `data` shows ",
              paste(paste0(disc[row(drop)[drop]], "/", cont[col(drop)[drop]]),
                    collapse = ", "),
              " correlated, and that correlation is being DROPPED -- the ",
              "levels are enumerated exactly and taken as independent of the ",
              "rest. Condition on the discrete one (`stratify`) if the association ",
              "carries information you need.")
  }
  list(specs = specs, cor = rho)
}

#' Describe the population a study enrolled
#'
#' Written the way a baseline demographics table reads. Each covariate takes
#' whichever summary the paper printed --- `mean`/`sd`, `median`/`iqr`,
#' a `cv` as a percent, or a proportion for a binary one --- and correlations
#' are given for the PAIRS that were reported, everything else being
#' independent.
#'
#' @param ... Named covariates. A continuous one takes a named vector, e.g.
#'   `WT = c(mean = 75, sd = 16)` or `CRCL = c(median = 92, iqr = c(62, 118))`.
#'   A binary one takes a single named proportion, e.g. `SEX = c(male = 0.55)`,
#'   which becomes levels `0`/`1` with that probability on `1`. A centre and
#'   spread are taken as what the paper reports for its enrolled patients, and
#'   are kept when the study gives a `range` for the covariate --- see
#'   [admStudy()]. `c(meanlog = , sdlog = )` states the distribution itself.
#' @param cor Correlations between covariate PAIRS, named `A.B`, e.g.
#'   `cor = c(WT.CRCL = 0.45)`. Pairs not named are independent, so a partial
#'   table needs no identity padding. A full matrix is accepted too.
#' @param dist `"lnorm"` (default) or `"normal"`, for the continuous margins.
#'   Lognormal is the usual choice for a positive covariate --- a normal margin
#'   wide enough to matter puts mass at or below zero, which is `NaN` inside any
#'   power or log term.
#'
#' @param data A data frame of individual covariates to derive the table
#'   FROM, instead of typing it out --- a digitised baseline listing, or the
#'   cohort itself in a simulation study. Each numeric column becomes a margin
#'   (a 0/1 column becomes a proportion, everything else a continuous margin
#'   matching that column's mean and SD), and every continuous PAIR gets its
#'   correlation --- taken on the LATENT scale, so on the logs for a lognormal
#'   margin, which is the conversion easiest to get wrong by hand. Anything
#'   named in `...` or `cor` overrides what the data would have given, so a
#'   column you would rather state yourself simply gets stated.
#' @return A covariate specification, as [covDist()] returns.
#' @seealso [admStudy()], which takes one; [covDraw()] to inspect it.
#' @export
admPopulation <- function(..., cor = NULL, dist = c("lnorm", "normal"),
                          data = NULL) {
  dist <- match.arg(dist)
  a <- list(...)
  pair_key <- function(x) {
    if (length(a) < 2L) return(x)
    pairs <- utils::combn(names(a), 2L, simplify = FALSE)
    hit <- vapply(pairs, function(p)
      identical(x, paste(p, collapse = ".")) ||
      identical(x, paste(rev(p), collapse = ".")), logical(1))
    if (sum(hit) == 1L) paste(sort(pairs[[which(hit)]]), collapse = "\r") else x
  }
  if (!is.null(data)) {
    d <- .admPopFromData(data, dist, a)
    a <- c(a, d$specs)
    # Explicit correlations override cohort values pairwise.
    if (is.null(cor)) { if (length(d$cor)) cor <- d$cor }
    else if (!is.matrix(cor)) {
      # Canonicalise unordered pairs without splitting dotted covariate names.
      user_keys <- vapply(names(cor), pair_key, character(1))
      data_keys <- vapply(names(d$cor), pair_key, character(1))
      cor <- c(cor, d$cor[!data_keys %in% user_keys])
    } else if (length(d$cor)) {
      # Full matrix overrides all cohort correlations.
      message("admixr2: `cor` is a full matrix, so the correlations the ",
              "cohort itself shows (",
              paste(sprintf("%s = %.2f", names(d$cor), d$cor),
                    collapse = ", "),
              ") are REPLACED rather than merged. Give `cor` as a named ",
              "vector of the pairs you mean to override if that is not what ",
              "you want.")
    }
  }
  if (!length(a) || is.null(names(a)) || any(!nzchar(names(a))))
    stop("admixr2: `admPopulation()` needs NAMED covariates, e.g. ",
         "admPopulation(WT = c(mean = 75, sd = 16)), or a `data` frame to ",
         "derive them from.", call. = FALSE)
  if (anyDuplicated(names(a)))
    stop("admixr2: `admPopulation()` covariate names must be unique; repeated: ",
         paste(sQuote(unique(names(a)[duplicated(names(a))])), collapse = ", "),
         ".", call. = FALSE)
  nms <- names(a)
  specs <- stats::setNames(
    lapply(seq_along(a), function(i) .admPopSpec(a[[i]], nms[i], dist)), nms)
  # What each covariate REPORTS -- a centre and a spread, as against the
  # distribution itself -- so a source's `range` can keep them. A covariate
  # taken from `data` was fitted to the patients and reports nothing.
  .rep <- Filter(Negate(is.null), stats::setNames(
    lapply(seq_along(a), function(i)
      if (!is.null(data) && nms[i] %in% names(d$specs)) NULL
      else .admPopReported(a[[i]])), nms))
  lv <- vapply(specs, function(s) !is.null(s[["values"]]), logical(1))
  specs <- lapply(specs, function(s) { s$.level <- NULL; s })
  # Unspecified pairs remain independent.
  R <- NULL
  if (!is.null(cor)) {
    if (is.matrix(cor)) {
      R <- cor
      # One set of names, however they were spelled.
      nmR <- rownames(R) %||% colnames(R)
      if (!is.null(nmR)) dimnames(R) <- list(nmR, nmR)
      if (is.null(nmR)) {
        # Require dimnames when matrix cor is used alongside data.
        if (!is.null(data))
          stop("admixr2: a matrix `cor` given alongside `data` must have ",
               "dimnames -- the covariates are ordered as declared and then ",
               "as derived from the data frame (",
               paste(sQuote(nms), collapse = ", "),
               "), which is not an order to rely on positionally.",
               call. = FALSE)
        dimnames(R) <- list(nms, nms)
      } else {
        if (!all(nms %in% nmR))
          stop("admixr2: matrix `cor` is missing ",
               paste(sQuote(setdiff(nms, nmR)), collapse = ", "),
               ". Name every declared covariate. Declared: ",
               paste(sQuote(nms), collapse = ", "), ".", call. = FALSE)
        R <- R[nms, nms, drop = FALSE]
      }
      # Refuse correlated discrete margins in matrix cor.
      off <- nms[lv][vapply(nms[lv], function(x)
        any(abs(R[x, setdiff(nms, x)]) > 0), logical(1))]
      if (length(off))
        stop("admixr2: matrix `cor` correlates ",
             paste(sQuote(off), collapse = " and "),
             ", which is a DISCRETE covariate. A level would then be a ",
             "truncation of the latent normal rather than a point, which ",
             "admixr2 refuses -- see covStrata(). Declare it independent.",
             call. = FALSE)
    } else {
      R <- diag(length(nms)); dimnames(R) <- list(nms, nms)
      cn <- names(cor)
      if (is.null(cn) || any(!nzchar(cn)))
        stop("admixr2: `cor` must name the PAIR it applies to, e.g. ",
             "cor = c(WT.CRCL = 0.45).", call. = FALSE)
      keys <- vapply(cn, pair_key, character(1))
      if (anyDuplicated(keys))
        stop("admixr2: `cor` names the same covariate pair more than once: ",
             paste(sQuote(cn[duplicated(keys)]), collapse = ", "), ".",
             call. = FALSE)
      for (k in seq_along(cor)) {
        pr <- strsplit(cn[k], ".", fixed = TRUE)[[1L]]
        # Match declared names because covariate names may contain dots.
        if (length(pr) != 2L || !all(pr %in% nms)) {
          hit <- nms[vapply(nms, function(x) startsWith(cn[k], paste0(x, ".")),
                            logical(1))]
          pr <- if (length(hit) == 1L)
            c(hit, substring(cn[k], nchar(hit) + 2L)) else pr
        }
        if (length(pr) != 2L || !all(pr %in% nms))
          stop("admixr2: `cor` entry '", cn[k], "' does not name two declared ",
               "covariates. Declared: ", paste(sQuote(nms), collapse = ", "),
               "; write the pair as 'A.B'.", call. = FALSE)
        if (any(lv[pr]))
          stop("admixr2: `cor` entry '", cn[k], "' correlates ",
               paste(sQuote(pr[lv[pr]]), collapse = " and "),
               ", which is a DISCRETE covariate. A level would then be a ",
               "truncation of the latent normal rather than a point, which ",
               "admixr2 refuses -- see covStrata(). Declare it independent.",
               call. = FALSE)
        R[pr[1L], pr[2L]] <- R[pr[2L], pr[1L]] <- cor[[k]]
      }
    }
  }
  out <- do.call(covDist, c(specs, list(cor = R, dist = dist)))
  attr(out, "reported") <- .admReportedStamp(.rep, out)
  out
}

#' Write down a published study
#'
#' One study, transcribed from one paper. It holds what the paper reported and
#' nothing else, is checked as you build it, and prints so the transcription can
#' be read back against the source before anything is fitted.
#'
#' A study contributes in one of two currencies, and this takes either:
#'
#' * **a published model** --- `model`, with the paper's parameter table as
#'   `est`;
#' * **digitised aggregate data** --- `E` with `sd` (or `sem`, or `V`).
#'
#' A study generated from a model is not a sample: its mean and covariance are
#' exact functions of that model's parameters, and `n` sets its RELATIVE WEIGHT
#' against the other studies rather than its precision. No standard error is
#' reported for a fit that includes one --- see [admStudies()].
#'
#' **Simulating a trial instead.** With `simulated = TRUE` the same `model` and
#' `est` describe a trial you are simulating --- a worked example, a design
#' evaluation, a recovery check --- rather than a paper. It is generated the
#' same way, but scored as `n` sampled patients, so the fit reports standard
#' errors as it would for digitised data. The summary is the trial's EXPECTED
#' one (population moments for `n` patients), not one random realisation of it.
#'
#' Nothing is solved here. The study is generated when it reaches the fit, so
#' building one is cheap and a mistake surfaces on `print()` rather than after a
#' long run.
#'
#' @param model The published model, as an nlmixr2-style function (or a parsed
#'   `rxUi`). Omit for a digitised study.
#' @param est Named vector of the paper's parameter estimates, on the scale the
#'   model's `ini()` is written on --- so `tcl = log(5.2)` for a clearance
#'   reported as 5.2. Omitted parameters keep the model's own `ini()` value.
#' @param v_denom Which denominator the supplied spread uses: `"unbiased"`
#'   (`n - 1`) or `"ml"` (`n`). Usually leave it unset --- the currency you
#'   wrote the study in already says which it is, and `admStudy()` resolves it
#'   and shows the answer when the study is printed.
#'
#'   `sd`/`sem` default to `"unbiased"`, because a **published** spread is the
#'   `n - 1` one; `V` defaults to `"ml"`, because handing over a covariance
#'   matrix is the deliberate act of someone who computed it, and the
#'   likelihood wants the ML denominator. Set it explicitly when your source
#'   breaks that pattern --- a `sd` you computed yourself with the ML
#'   denominator, say. A published `model` is always `"ml"`: its moments are
#'   generated at that denominator, so `"unbiased"` is refused rather than
#'   applied to a `V` that is already right.
#' @param E,V,sd,sem Digitised aggregate data: the reported mean profile `E`,
#'   with its spread as `sd` (per timepoint), `sem` (converted using `n`), or a
#'   full covariance `V`.
#' @param n Number of subjects the study reports on. Taken from `population`
#'   when that is the cohort's data frame.
#' @param times Observation times.
#' @param dose What each patient gets, in the [rxode2::et()] terms an nlmixr2
#'   dataset uses. One of:
#'   * an amount, `dose = 200` (one bolus at time 0);
#'   * an event table, `dose = rxode2::et(amt = 200, ii = 12, addl = 6, dur = 1)`;
#'   * a function of covariates returning either of those --- what you would
#'     write for one subject, with the covariates as its arguments:
#'     `dose = function(WT) 2 * WT` for 2 mg/kg, or
#'     `dose = function(WT) rxode2::et(amt = pmin(15 * WT, 2000), ii = 12,
#'     addl = 6, dur = 1)` for a capped mg/kg infusion every 12 h;
#'   * a dosing table by covariate band, `dose = doseBands(CRCL, breaks = 30,
#'     amt = c(100, 200))` --- see [doseBands()]. A band's dose may itself
#'     depend on a covariate: `doseBands(CRCL, breaks = 30, amt = c(5, 10),
#'     per = WT)` for 5 or 10 mg/kg by CrCl band.
#'
#'   A function or a table expands the study into one study per dose group,
#'   each with its own dose, so the pooled analysis model needs no dose rule.
#'   A function is evaluated at `strata_nodes` quadrature nodes (default 9) over
#'   the covariates it reads, each node a study with its share of `n`; a table
#'   splits the population exactly at its band edges, which nodes cannot do for
#'   a stepwise rule, so write a step as `doseBands()`, not as an `ifelse()` in
#'   a function (a kink such as a cap, `pmin(15 * WT, 2000)`, is likewise only
#'   approximated unless `strata_nodes` is raised). admixr2 warns, naming the
#'   covariate and where, when a dose rule jumps or bends sharply. Covariates correlated with the dosing ones are conditioned
#'   on each node or band. A `range` on a dosing covariate gives the enrolled
#'   span, and the groups are cut inside it. Both need a published or simulated
#'   `model`: a digitised pooled `E`/`V` cannot be split into per-dose profiles.
#' @param simulated `FALSE` (default): `model` is a PUBLISHED model, a
#'   meta-analysis source with no standard errors. `TRUE`: `model` and `est` are
#'   the truth of a trial you are SIMULATING, which is scored as `n` sampled
#'   patients and gets standard errors. Needs a `model`.
#' @param occasions For a model with inter-occasion variability
#'   (`iov.cl ~ 0.1 | occ`): the occasion of each observation time, one value per
#'   element of `times`, as an `occ` data column would give it (e.g.
#'   `times = c(2, 6, 98, 102)`, `occasions = c(1, 1, 2, 2)`). The values are the
#'   levels given to `admData(occasions = )`; they must not go back to an earlier
#'   occasion. A new occasion starts at the one dose between the previous occasion's
#'   last observation and its own first (an `et()` dose table), or at its first observation when there is none; with several doses in between give `occasion_starts`. A published `model` written with an IOV
#'   term (`iov.cl ~ 0.05 | occ`) needs this too, and is generated with one random
#'   effect per occasion. A `model` WITHOUT such a term may also be given
#'   `occasions`: it is generated as written, and the labels apply in the fitted
#'   model, so the study asserts that its population has no between-occasion
#'   variance (leave them out to let it inform only the total variance). Only `adgh`
#'   and `admc` fit IOV.
#' @param occasion_starts Optional, with `occasions`: the time each observed occasion
#'   after the first begins (the dose that opens it), one per such occasion.
#'   Required when several doses fall between two occasions' observations.
#' @param ev An event table from [rxode2::et()]; the same as giving it as
#'   `dose`, kept for code written before `dose` took one.
#' @param population The population the study enrolled --- see
#'   [admPopulation()]. Covariates the model reads are integrated over it.
#'   A **data frame** of enrolled subjects is accepted directly and read into
#'   a table, taking `n` from its row count. EVERY column that is not a
#'   reserved data column (`ID`, `TIME`, `DV`, `AMT`, ...) becomes a covariate,
#'   including ones this model does not read --- a covariate another source
#'   fitted is still evidence here, and each one adds a quadrature axis, so
#'   drop the columns you do not want integrated over.
#' @param at Named list pinning a covariate at a value, for a study reported in
#'   one subgroup, e.g. `at = list(SEX = 1)`. A pinned covariate must be omitted
#'   from `population`.
#' @param by Covariate the paper reports results SEPARATELY by, e.g.
#'   `by = "SEX"`. Expands a published model into one study per level; digitised
#'   subgroup profiles must be supplied as separate studies.
#' @param strata_nodes Quadrature resolution for a CONTINUOUS covariate the
#'   source carries within-study information on, i.e. how many nodes it is cut
#'   into. Default 9. Raise it for precision, at a multiplicative cost: a source
#'   cut on two continuous
#'   covariates becomes `strata_nodes^2` studies, and each is solved. Discrete
#'   covariates are unaffected --- their levels are exact and cost one stratum
#'   each. Note that the objective VALUE depends on this, so two fits are only
#'   comparable at the same resolution; admixr2 records it per study and
#'   [anova()] checks it.
#'
#'   Where the nodes are cut on the span of the source and analysis models
#'   rather than the product grid, two error sources remain and neither is
#'   reduced by raising `strata_nodes`. A `subgroup` puts the nodes on a fine
#'   cloud, which carries a quadrature error of its own, and the recombination
#'   that thins that cloud preserves a set of polynomial moments rather than
#'   the integrand the objective contains. `strata_nodes` refines the moment
#'   matching against the same cloud. admixr2 sizes and certifies the cloud at
#'   admission --- against a coarser cloud, and against nonlinear probes the
#'   recombination did not match by construction --- and keeps the product grid
#'   when it cannot. Untruncated margins reproduce the product objective to
#'   ~1e-08; a truncated one to ~3e-05.
#' @param range Optional named list giving the span of the patients that
#'   `population` describes, e.g. `range = list(WT = c(52, 118))` --- the
#'   minimum and maximum a baseline table prints beside its mean and SD. The
#'   covariate becomes bounded to it, whether the source carries a contrast
#'   along it (the nodes are then cut inside the range) or is integrated over
#'   it.
#'
#'   A baseline table describes the patients who were enrolled, so a centre
#'   and spread it reports --- `mean` or `median` with `sd`, `cv` or `iqr` ---
#'   HOLD inside the range: admixr2 uses the distribution whose truncation to
#'   the range has them. Truncating the distribution fitted to them instead
#'   narrows it a second time: mean 75, SD 16 with the range 46--118 came out
#'   at mean 74.8, SD 14.6. Nobody is selected by a `range`, so the other
#'   covariates keep their declared distributions. If no distribution inside
#'   the range has the reported centre and spread, the study is refused; the
#'   numbers then describe more patients than the range holds, which is what
#'   `subgroup` is for. A covariate given by `meanlog`/`sdlog`, a `quantile`
#'   function or levels states the distribution itself and is bounded as it
#'   stands.
#'
#'   Not wanted when `population` is the patients themselves, since the
#'   margins are then fitted to exactly who was enrolled. An unnamed value is
#'   allowed only when the source itself carries a contrast along exactly one
#'   covariate --- which covariate an unnamed range belongs to is a question
#'   about the source, so the answer does not change with the model being
#'   fitted to it.
#' @param subgroup Optional named list saying that the source is only PART of
#'   the population `population` describes: the patients inside this span,
#'   e.g. `subgroup = list(CRCL = c(30, 60))` for a paper that reports one
#'   renal-function group against the baseline table of the whole trial. The
#'   declared distribution is truncated to the span as it stands, and the
#'   covariates correlated with it are conditioned on it --- patients with a
#'   low creatinine clearance are lighter too. The unnamed form follows the
#'   same rule as for `range`. A covariate takes a `range` or a `subgroup`,
#'   not both.
#' @param label Optional display name; otherwise taken from the argument name in
#'   [admStudies()].
#'
#' @section Within-study and between-study information is derived, not declared:
#'
#' What a source can say about a covariate is a property of that source's own
#' model, so admixr2 works it out and there is nothing to set.
#'
#' A source carries **within-study information** on a covariate when its model
#' ESTIMATED the covariate's coefficient. That paper reports a contrast along
#' it, so the source is cut into nodes and the contrast is carried into the
#' fit. A covariate the model merely READS does not qualify --- weight at a
#' fixed allometric exponent carries no fitted effect to recover, and cutting
#' on it would buy nodes and no evidence.
#'
#' Any other covariate is **integrated over the source's covariate
#' distribution**, and its effect is informed by **between-study information**
#' only, the differences between the populations of the sources. There is no
#' contrast in that paper to use, and splitting it on a covariate its model
#' never saw would manufacture evidence. That covers both the covariate the
#' model never mentions and the one it reads at an asserted coefficient;
#' [print()] names them separately, because only the second is easy to mistake
#' for within-study information.
#'
#' Which covariates a source carries within-study information on comes from
#' that source. Which of them admixr2 has to cut into nodes is narrowed to the
#' ones the **analysis** model reads, and that narrowing is exact: if the
#' model's prediction does not move across a source's nodes, the mixture those
#' nodes collapse to is a sufficient statistic for it, so the objective is
#' unchanged to eight decimal places while the study count falls. Measured on a
#' source with within-study information on two covariates and an analysis model
#' reading one, collapsing the unread one moved the objective by 0.00004 and
#' collapsing the read one by 73.6.
#'
#' This matters and is why it is not left to the caller: a covariate every
#' source integrates over is not identified against a random effect on the same
#' parameter. Measured over 720 replicates, coverage was 0.933 with
#' within-study information in one source and 0.925 with it in all of them,
#' against **0.817 with none**.
#'
#' A source given as digitised `E`/`V` has no model to derive from and is
#' integrated over whatever it declares. Use one `admStudy(..., at = ...)` per
#' reported subgroup to enter a paper that published by subgroup.
#'
#' `stratify` was removed; [covStrata()] still takes it for working with a
#' covariate distribution directly. `strata_nodes` and `range` remain: the
#' first is a precision setting and the second is a fact about the source,
#' neither of which is a statement about what a source informs.
#'
#' @section Dependence between covariates for a source given as a model:
#'
#' A source's moments are generated from its own model, so they hold the
#' dependence between covariates that the model can express and no more. A
#' covariate the model omits sits in a random effect, which is independent of
#' the covariates in the model. For such a source admixr2 sets a declared
#' correlation with the omitted covariate to zero unless the source's model
#' carries it. The model carries it through an ESTIMATED coefficient of the
#' other covariate on the parameter the omitted one acts on. When both
#' covariates are omitted, it carries it when they act on the same parameter,
#' or on parameters whose random effects the model's `omega` joins.
#'
#' Measured over 81 replicates with a declared correlation of 0.45 between
#' weight and creatinine clearance, for sources whose model estimates
#' clearance on creatinine clearance and omits weight on volume: the weight
#' exponent was biased by -27% with the declared correlation and by -1% with
#' it set to zero.
#'
#' Where a covariate acts is read from the analysis model, so this is decided
#' in the fit, which reports each correlation it set to zero.
#' `print(studies, model = )` shows the same beforehand. The two models are
#' matched by the names of their parameters, so write a parameter the same way
#' in both. A correlation is left as declared, with a warning, when this cannot
#' be decided: the covariate acts on a parameter the source's model does not
#' have with a random effect, the source's model carries the dependence for
#' some parameters only, or a model reads one of the covariates inside a
#' branch. It is also left as declared, without a warning, when the source's
#' `subgroup` or dose rule conditions on one of the two covariates, because that
#' correlation says who was enrolled. Digitised sources are not affected: data
#' hold the dependence.
#'
#' @return An `admStudy` object.
#' @seealso [admStudies()] to collect several, [admPopulation()] for the
#'   baseline table.
#' @export
admStudy <- function(model = NULL, est = NULL,
                     E = NULL, V = NULL, sd = NULL, sem = NULL,
                     n = NULL, times = NULL, dose = NULL, ev = NULL,
                     population = NULL, at = NULL, by = NULL,
                     strata_nodes = NULL, range = NULL, subgroup = NULL,
                     label = NULL, v_denom = NULL, simulated = FALSE,
                     occasions = NULL, occasion_starts = NULL) {
  # WHETHER A COVARIATE IS CONDITIONAL OR MARGINAL IS NOT A USER CHOICE. It is a
  # property of the source's own model -- conditional when that model ESTIMATED
  # the covariate's coefficient, marginal when it never mentions the covariate
  # or reads it at an asserted one -- so admixr2 derives it and there is nothing
  # to declare.
  # `strata_nodes` and `range` STAY, because neither is that choice: one is a
  # precision setting and the other is a fact about the source. It is the span the source
  # ENROLLED, and it is needed exactly when the declared distribution is wider
  # than the enrolment -- a `mean +/- SD` transcribed from a baseline table has
  # tails where nobody was, and strata cut from it credit the paper there.
  # Measured on a lognormal declared at meanlog log(76), sdlog 0.30: cut from
  # the full distribution the nodes span 20-294 kg and the mixture reproduces
  # E[(WT/70)^0.75] = 1.09089, the declared population's value; cut from the
  # 10th-90th they span 52-112 and reproduce 1.07533, the truncated
  # population's. Both are exact quadratures -- of DIFFERENT populations, and
  # only one of them is the one the paper reported moments for.
  #
  # `stratify` IS NOT A FIELD HERE. It stays an internal field of the plain
  # study specs .admMaterialise() builds, where covStrata(), the internal
  # callers and a deliberately uncut reference fit set it; an `admStudy`
  # object carries the model the derivation reads instead. It used to be
  # carried as a hardcoded NULL, which made every reader of it on this object
  # -- print()'s "within-study information on nothing" line among them -- unreachable code that
  # looked live.
  # Record the supplied spread before deriving V or replacing sd from sem.
  .from_spread <- is.null(V) && (!is.null(sd) || !is.null(sem))
  # Use the model expression only in construction-time messages.
  nm  <- label %||% tryCatch({
    .e <- substitute(model)
    if (is.name(.e)) as.character(.e) else "study"
  }, error = function(e) "study")
  bad <- function(...) stop("admixr2: study '", nm, "': ", ..., call. = FALSE)
  has_model <- !is.null(model)
  has_data  <- !is.null(E)
  if (has_model && any(!vapply(list(E, V, sd, sem), is.null, logical(1))))
    bad("has BOTH a `model` and digitised summary fields (`E`, `V`, `sd` or ",
        "`sem`). A study contributes in one ",
        "currency: the model it published, or the aggregate data it printed.")
  if (!has_model && !has_data)
    bad("needs either a `model` (with `est`) or digitised `E` (with ",
        "`sd`, `sem` or `V`).")
  if (!isTRUE(simulated) && !isFALSE(simulated))
    bad("`simulated` must be TRUE or FALSE.")
  if (!is.null(occasions)) {
    if (!is.numeric(occasions) || length(occasions) != length(times) ||
        anyNA(occasions))
      bad("`occasions` needs one numeric occasion label per element of `times`.")
  }
  if (!is.null(occasion_starts) &&
      (is.null(occasions) || !is.numeric(occasion_starts) || anyNA(occasion_starts)))
    bad("`occasion_starts` is numeric and goes with `occasions`.")
  if (simulated && !has_model)
    bad("`simulated = TRUE` needs a `model` and `est` to simulate the trial ",
        "from; digitised data is already a sample.")
  if (!has_model && !is.null(est))
    bad("digitised data cannot have `est`; estimates belong to a published ",
        "`model` source.")
  if (!has_model && !is.null(by))
    bad("digitised data cannot be expanded with `by`: one reported mean/spread ",
        "profile contains no separate subgroup profiles. Create one ",
        "admStudy(..., at = ...) per reported subgroup instead.")
  # (`range` is not among them: it bounds the population a digitised study is
  # integrated over, and needs no model.)
  if (!has_model && (!is.null(subgroup) || !is.null(strata_nodes)))
    bad("digitised data cannot take ",
        paste(sQuote(c("subgroup", "strata_nodes")[
          c(!is.null(subgroup), !is.null(strata_nodes))]), collapse = " or "),
        ": both bear only on the strata a published model is cut into, and ",
        "there is no model here to condition.")
  # A cohort data frame supplies its own sample size.
  if (is.data.frame(population) && is.null(n)) n <- nrow(population)
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n <= 0)
    bad("needs a positive `n` -- the number of subjects it reports on.")
  if (is.null(times) || !length(times)) bad("needs `times`.")
  if (!is.numeric(times) || any(!is.finite(times)))
    bad("`times` must be finite numbers.")
  # ONE dose rule. `ev` is the released spelling of an event-table `dose`.
  if (!is.null(ev)) {
    if (!is.null(dose))
      bad("has both `dose` and `ev`; give the event table as `dose`.")
    dose <- ev
  }
  .dk <- .admDoseKind(dose)
  .dose_strata <- NULL
  if (is.null(dose) || is.na(.dk))
    bad("needs a `dose`: an amount (dose = 200), an event table ",
        "(dose = rxode2::et(...)), a dosing table (dose = doseBands(CRCL, ",
        "breaks = 30, amt = c(100, 200))), or a function of covariates ",
        "(dose = function(WT) 2 * WT).")
  if (.dk == "amt" && (length(dose) != 1L || !is.finite(dose) || dose < 0))
    bad("a numeric `dose` must be one finite non-negative amount; use an ",
        "event table, doseBands() or a function of covariates for anything else.")
  if (.dk %in% c("bands", "fun")) {
    .what <- if (.dk == "bands") "doseBands()" else "a dose function"
    if (!has_model)
      bad("digitised data cannot take ", .what, ": a single pooled E/V cannot ",
          "be split into per-dose profiles. Enter one admStudy() per reported ",
          "dose group instead.")
    if (!is.null(by))
      bad("has both ", .what, " and `by`; a study is split one way. Give the ",
          "dose as a function of both covariates instead, e.g. ",
          "function(WT, SEX) ...")
  }
  if (length(at)) {
    if (is.null(names(at)) || any(!nzchar(names(at))) || anyDuplicated(names(at)))
      bad("`at` must have unique, non-empty covariate names, e.g. ",
          "at = list(SEX = 1).")
    if (!all(vapply(as.list(at), function(x)
      length(x) == 1L && (is.numeric(x) || is.logical(x)) && is.finite(x),
      logical(1))))
      bad("every `at` value must be one finite number.")
  }

  ui <- NULL
  if (has_model) {
    ui <- tryCatch(suppressMessages(rxode2::rxode2(model)),
                   error = function(e)
                     bad("`model` could not be parsed: ", conditionMessage(e)))
    known <- ui$iniDf$name
    chk <- function(x, what) {
      if (is.null(x)) return(invisible())
      if (is.null(names(x)) || any(!nzchar(names(x))))
        bad("`", what, "` must be a NAMED vector, e.g. ", what,
            " = c(tcl = ...).")
      unk <- setdiff(names(x), known)
      if (length(unk))
        bad("`", what, "` names ", paste(sQuote(unk), collapse = ", "),
            ", which the model's `ini()` does not declare. Declared: ",
            paste(sQuote(known), collapse = ", "), ".")
    }
    chk(est, "est")
    if (anyDuplicated(names(est)))
      bad("`est` parameter names must be unique; repeated: ",
          paste(sQuote(unique(names(est)[duplicated(names(est))])),
                collapse = ", "), ".")
    if (length(est) && (!is.numeric(est) || any(!is.finite(est))))
      bad("`est` must contain finite numeric parameter estimates.")
    # Put published estimates directly into the source model.
    if (length(est)) {
      d <- ui$iniDf
      d$est[match(names(est), d$name)] <- unname(est)
      ui$iniDf <- d
    }
    # A model written with an IOV term (`iov.cl ~ 0.05 | occ`): one eta per occasion
    # level, switched by time, with this study's occasion starts pinned as covariates.
    .iovui <- if (!is.null(occasions))
      tryCatch(.admIovSourceUi(ui, sort(unique(occasions))),
               error = function(e) bad(conditionMessage(e)))
    if (!is.null(.iovui)) {
      ui <- .iovui
      .lv <- sort(unique(occasions))
      .st <- .admOccStarts(times, occasions, .lv, .admEtDoseTimes(dose), occasion_starts)[-1L]
      at <- utils::modifyList(as.list(stats::setNames(.st, paste0("iov_s", seq_along(.lv))[-1L])),
                              as.list(at))
    } else if (is.null(occasions) && .admHasIov(ui)) {
      bad("`model` has an inter-occasion term (`| occ`), so the study needs `occasions`: ",
          "the occasion of each time in `times`.")
    }
    # A model WITHOUT an IOV term and `occasions`: generated as written (no occasion
    # variance), and the labels apply in the analysis model only -- which makes this
    # study assert that its population has no between-occasion variation.
  } else {
    spread <- if (is.null(V)) sem %||% sd else NULL
    if (!is.null(spread) &&
        (!is.numeric(spread) || any(!is.finite(spread)) || any(spread < 0)))
      bad("`sd` and `sem` must contain finite, non-negative numbers.")
    if (!is.null(sem)) {
      if (!is.null(sd)) bad("has both `sd` and `sem`; give one.")
      # Convert SEM covariance back to per-subject covariance.
      sd <- as.numeric(sem) * sqrt(n)
    }
    if (is.null(V) && is.null(sd))
      bad("digitised data needs a spread: `sd` per timepoint, `sem`, or a ",
          "full `V`.")
    if (is.null(V)) V <- as.numeric(sd)^2
    if (length(E) != length(times))
      bad("`E` has ", length(E), " values but `times` has ", length(times), ".")
  }
  # Published sd/sem uses n-1; supplied V and model moments use ML.
  if (!is.null(v_denom)) {
    if (!is.character(v_denom) || length(v_denom) != 1L ||
        !v_denom %in% c("ml", "unbiased"))
      bad("`v_denom` must be \"ml\" or \"unbiased\".")
    if (has_model && identical(v_denom, "unbiased"))
      bad("`v_denom = \"unbiased\"` does not apply to a published `model`: ",
          "its moments are generated at the ML denominator, so there is ",
          "nothing to convert.")
  } else {
    v_denom <- if (.from_spread) "unbiased" else "ml"
  }
  # Extract non-reserved columns as candidate covariates.
  if (is.data.frame(population)) {
    drop <- names(population)[toupper(names(population)) %in% .ADM_DATA_COLS]
    keep <- setdiff(names(population), drop)
    if (!length(keep))
      bad("`population` is a data frame with no covariate columns -- it has ",
          "only ", paste(sQuote(names(population)), collapse = ", "),
          ", which are data columns rather than covariates.")
    if (length(drop))
      message("admixr2: study ", sQuote(nm), ": reading ",
              paste(sQuote(keep), collapse = ", "), " from `population`; ",
              paste(sQuote(drop), collapse = ", "),
              if (length(drop) == 1L) " is a data column, not a covariate."
              else " are data columns, not covariates.")
    population <- admPopulation(data = population[, keep, drop = FALSE])
  }
  # What each covariate REPORTS, for `range` below. admPopulation() and
  # covDist() record it; a plain list still says it here, and the canon is
  # about to turn `mean`/`sd` into the distribution's own parameters.
  .reported <- attr(population, "reported")
  if (is.null(.reported) && is.list(population) && !inherits(population, "covDist"))
    .reported <- Filter(Negate(is.null), lapply(
      population[setdiff(names(population), .ADM_COV_META)], .admPopReported))
  # Canonicalise population so plain lists match admPopulation() structures.
  if (!is.null(population))
    population <- tryCatch(.admCovDistCanon(population),
                           error = function(e) bad("`population` is not a ",
                                                   "valid covariate ",
                                                   "specification: ",
                                                   conditionMessage(e)))
  # THE SECOND DOOR: `population` also takes a plain list, which the canon lets
  # through untouched. `jointOwn` separates the sampler admixr2 built from
  # `cor` -- the supported path, on every correlated population -- from one the
  # caller wrote.
  if (is.function(population[["joint"]]) &&
      !isTRUE(population[["jointOwn"]]))
    bad("`population` carries its own `joint` sampler, which is not accepted ",
        "yet. Declare the margins and give `cor` instead; an arbitrary ",
        "sampler -- a vine copula among them -- is planned, not released.")
  # `range` IS THE SPAN OF THE PATIENTS `population` DESCRIBES, so it is a fact
  # about the population and is applied to it here, once: every covariate with
  # a range becomes a bounded margin that keeps its reported centre and spread
  # -- see .admCovEnrol(). Nobody was selected, so the other covariates are not
  # conditioned on it. `subgroup` is the other fact, a source that is only part
  # of the declared population; it travels on as the span to cut and condition.
  if (!is.null(population) && is.null(attr(population, "reported")))
    .reported <- .admReportedStamp(.reported, population)
  .enrolled <- NULL; .kept <- NULL
  # `subgroup` in the form the fit will read it, where that can already be
  # said: a named list always, the short form when this source carries a
  # contrast along exactly one covariate. Checked here so a mistyped one fails
  # while the study is written; the short form that cannot be resolved yet is
  # refused at the fit, which is where it always was.
  if (!is.null(subgroup) && is.null(population))
    bad("`subgroup` is a part of the population `population` describes, and ",
        "there is no `population`.")
  .subgroup <- if (is.null(subgroup)) NULL else tryCatch(
    .admStudySpan(subgroup,
                  .admStudyBandNames(list(ui = ui, population = population, by = by)),
                  .admCovSpecNames(population), nm, "subgroup"),
    # only WHICH covariate the short form belongs to waits for the fit
    error = function(e)
      if (grepl("does not say which", conditionMessage(e), fixed = TRUE)) NULL
      else stop(e))
  if (!is.null(.subgroup))
    .subgroup <- .admStudySpanCheck(.subgroup, .admCovSpecNames(population), nm,
                                    "subgroup")
  if (!is.null(range)) {
    if (is.null(population))
      bad("`range` is the span of the patients `population` describes, and ",
          "there is no `population`.")
    .enrolled <- .admStudySpan(
      range, .admStudyBandNames(list(ui = ui, population = population, by = by)),
      .admCovSpecNames(population), nm, "range")
    .both <- intersect(names(.enrolled), names(.subgroup))
    if (length(.both))
      bad(paste(sQuote(.both), collapse = ", "), " has both a `range` and a ",
          "`subgroup`. `range` is the span of the patients `population` ",
          "describes; `subgroup` says this source is only part of them. Give ",
          "the one that is true.")
    # for print(): the covariates whose reported numbers the range keeps --
    # asked the way .admCovEnrol() asks, so the two cannot disagree
    .cdn <- .admCovDistCanon(population)
    .kept <- Filter(Negate(is.null), stats::setNames(lapply(names(.enrolled),
      function(cv) .admReportedFor(.reported, cv, .admCovParent(.cdn[[cv]]))),
      names(.enrolled)))
    population <- .admCovEnrol(population, .enrolled, nm, reported = .reported)
    .enrolled <- lapply(.enrolled, function(r) sort(as.numeric(unlist(r))))
  }
  if (!is.null(by)) {
    if (!is.character(by) || length(by) != 1L || is.na(by) || !nzchar(by))
      bad("`by` must be one non-empty covariate name.")
    declared <- .admCovSpecNames(population)
    if (!by %in% declared)
      bad("`by` names ", sQuote(by), ", which `population` does not declare. ",
          "Declared: ", paste(sQuote(declared), collapse = ", "), ".")
    if (is.null(population[[by]][["values"]]))
      bad("`by` must name a discrete population margin with declared levels.")
  }
  if (.dk %in% c("bands", "fun")) {
    .what <- if (.dk == "bands") "doseBands()" else "the dose function"
    .dcv  <- .admDoseCovs(dose)
    if (.dk == "fun" && (!length(.dcv) || "..." %in% .dcv))
      bad("a dose function takes the covariates it reads as named arguments, ",
          "e.g. function(WT) 2 * WT", if (!length(.dcv))
            "; a dose that reads no covariate is just a number." else ".")
    .miss <- setdiff(.dcv, .admCovSpecNames(population))
    if (length(.miss))
      bad(.what, " reads ", paste(sQuote(.miss), collapse = ", "), ", which ",
          "`population` does not declare. Declare ",
          if (length(.miss) == 1L) "it" else "them",
          " in `population = admPopulation(...)`.")
    .pin <- intersect(.dcv, names(at))
    if (length(.pin))
      bad("`at` pins ", paste(sQuote(.pin), collapse = ", "), " but ", .what,
          " reads ", if (length(.pin) == 1L) "it" else "them", " too.")
    if (.dk == "bands") {
      .bcv <- dose[["covariate"]]
      if (!is.null(population[[.bcv]][["values"]]))
        bad("doseBands() needs a CONTINUOUS covariate; ", sQuote(.bcv),
            " is declared with levels. Give `dose` as a function of it ",
            "instead, e.g. function(", .bcv, ") c(100, 150)[", .bcv, " + 1].")
      .brng <- (if (is.list(subgroup)) subgroup[[.bcv]]) %||% .enrolled[[.bcv]]
      if (!is.null(.brng) && (!is.numeric(.brng) || length(.brng) != 2L ||
                              anyNA(.brng) || .brng[1L] >= .brng[2L]))
        bad("`subgroup` for ", sQuote(.bcv), " must be two increasing values, ",
            "e.g. subgroup = list(", .bcv, " = c(15, 75)).")
      # A band whose amount reads a covariate (`per`, or a function): evaluate
      # it at the nodes the fit will cut inside the band, so a negative or
      # missing amount fails while the study is written down.
      .bcd <- .admCovDistCanon(population)
      .nrng <- if (is.list(subgroup) && !is.null(names(subgroup))) subgroup else NULL
      .nn <- strata_nodes %||% .ADM_STRATA_NODES
      for (.k in seq_len(.admDoseNBands(dose))) {
        .S <- .admDoseBandNodeSet(.bcd, dose, .k)
        if (is.null(.S)) next
        .span <- .admDoseBandSpan(dose, .k, .brng)
        if (is.null(.span)) next
        .crk <- utils::modifyList(as.list(.nrng %||% list()),
                                  stats::setNames(list(.span), .bcv))
        .stl <- tryCatch(
          .admCovStrata(population, .S, .nn, warn_range = FALSE, cov_range = .crk),
          error = function(e) bad("could not cut ", paste(.S, collapse = ", "),
                                  " into dose groups inside band ",
                                  sQuote(.admDoseBandWhere(dose, .k)), ": ",
                                  conditionMessage(e)))
        # build each node's event table through et(), so whatever it rejects
        # fails here
        for (.nd in .stl)
          tryCatch(.admDoseBandEv(dose, .k, .nd$cov),
                   error = function(e) bad(sub("^admixr2: ", "",
                                               conditionMessage(e))))
        # one vectorised call where the band's dose is one amount rule;
        # combined phases and et() results are probed point by point, on the
        # total of the event table rxode2 builds (addl expanded)
        .ak <- if (is.null(dose[["parts"]])) dose[["amt"]][[.k]]
        .vf <- if (is.function(.ak)) .ak
               else if (is.numeric(.ak) && length(.ak) == 1L && !is.null(dose[["per"]]))
                 function(...) .ak * list(...)[[dose[["per"]]]]
        .hit <- .admDoseRough(.vf,
                              function(cv) .admDoseTotal(.admDoseBandEv(dose, .k, cv)),
                              population, .admDoseBandAmtCovs(dose, .k), .crk)
        if (!is.null(.hit))
          .admDoseRoughWarn(.hit, paste0("the dose in band ",
                                         sQuote(.admDoseBandWhere(dose, .k))),
                            .nn, band_of = .bcv)
      }
    } else {
      # Evaluate at the nodes the fit will use, so a dose that is negative,
      # missing or not a single number anywhere fails while the study is
      # written down -- a NORMAL weight's tail node below 0 kg, say.
      # an unnamed subgroup belongs to the one dosing covariate, as at materialise
      .rng <- if (is.list(subgroup) && !is.null(names(subgroup)))
        subgroup[intersect(names(subgroup), .dcv)]
      else if (is.numeric(subgroup) && length(.dcv) == 1L)
        stats::setNames(list(subgroup), .dcv)
      if (!length(.rng)) .rng <- NULL
      .dsk <- list(population, .dcv, strata_nodes %||% .ADM_STRATA_NODES, .rng)
      .stl <- tryCatch(
        .admCovStrata(population, .dcv, .dsk[[3L]], warn_range = FALSE, cov_range = .rng),
        error = function(e) bad("could not cut ", paste(.dcv, collapse = ", "),
                                " into dose groups: ", conditionMessage(e)))
      for (.nd in .stl)
        tryCatch(.admDoseEvAt(dose, .nd$cov),
                 error = function(e) bad(conditionMessage(e)))
      .dose_strata <- list(key = .dsk, strata = .stl)
      # Probed on a fine grid along EACH covariate the function reads -- the
      # nodes themselves only lie on a line for one covariate.
      .hit <- .admDoseRough(dose,
                            function(cv) .admDoseTotal(.admDoseEvAt(dose, cv)),
                            population, .dcv, .rng)
      if (!is.null(.hit))
        .admDoseRoughWarn(.hit, "the dose function", .dsk[[3L]])
    }
  }
  overlap <- intersect(names(at), .admCovSpecNames(population))
  if (length(overlap))
    bad("`at` pins ", paste(sQuote(overlap), collapse = ", "),
        ", but `population` also gives ",
        if (length(overlap) == 1L) "it a distribution" else "them distributions",
        ". Remove the pinned covariate from `population`; conditioning a ",
        "dependent population requires its conditional distribution.")
  # an infusion with no `cmt` into an oral depot: plausible numbers, wrong route
  if (!is.null(ui))
    .admDoseCheckCmt(dose, ui, nm, population)
  structure(list(
    ui = ui, model = model,
    E = E, V = V, n = as.numeric(n), times = as.numeric(times),
    dose = dose, population = population, at = at, by = by,
    strata_nodes = strata_nodes, range = .enrolled, subgroup = subgroup,
    label = label, v_denom = v_denom, simulated = simulated,
    .dose_strata = .dose_strata, .kept = .kept, occasions = occasions,
    occasion_starts = occasion_starts),
    class = "admStudy")
}

#' @export
print.admStudy <- function(x, ...) {
  nm <- x$label %||% "study"
  kind <- if (is.null(x$ui)) "digitised DATA"
          else if (isTRUE(x$simulated)) "SIMULATED trial" else "published MODEL"
  cat("admixr2 study '", nm, "'  -- ", kind, "\n", sep = "")
  dz <- .admDoseLabel(x$dose)
  cat(sprintf("  design    n = %s, %s, %d times (%g - %g)\n",
              format(x$n), dz, length(x$times), min(x$times), max(x$times)))
  if (inherits(x$dose, "admDoseBands")) {
    cat("  dose      by ", x$dose[["covariate"]], " band:\n", sep = "")
    # a band whose function returns its own et() is built at the medians
    .med <- tryCatch(.admDoseMedians(x$dose, x$population), error = function(e) NULL)
    .tab <- .admDoseTable(x$dose, .admDefaultCmt(x$ui), cov = .med)
    cat(paste0("            ", utils::capture.output(
      print(.tab, row.names = FALSE, right = FALSE))), sep = "\n")
    if (isTRUE(attr(.tab, "built_at")))
      cat("            (a band given as a function returning et() is shown at ",
          paste(sprintf("%s = %s", names(.med), vapply(.med, function(v)
            format(signif(v, 3)), "")), collapse = ", "),
          ", the population medians)\n", sep = "")
  }
  if (is.function(x$dose))
    cat("  dose      function(", paste(.admDoseCovs(x$dose), collapse = ", "),
        ") ", paste(deparse(body(x$dose)), collapse = " "), "\n", sep = "")
  # Show resolved defaults in the collection pre-flight, not per study.
  if (is.null(x$ui))
    cat(sprintf("  V scale   %s denominator%s\n", x$v_denom %||% "ml",
                if (identical(x$v_denom, "unbiased"))
                  "  (published spread; converted to ML for the fit)" else ""))
  if (!is.null(x$ui)) {
    ini <- x$ui$iniDf
    cvs <- .admAllCovs(x$ui)
    cat(sprintf("  model     %d estimated parameter%s%s\n",
                sum(!ini$fix), if (sum(!ini$fix) == 1L) "" else "s",
                if (length(cvs)) paste0("; reads ", paste(cvs, collapse = ", "))
                else ""))
    if (isTRUE(x$simulated))
      cat("  reported  a simulated trial of n patients; scored as a sample, ",
          "with standard errors\n", sep = "")
    else
      cat("  reported  a published model; no standard error is available for a ",
          "fit that includes one\n", sep = "")
  } else {
    cat(sprintf("  reported  mean profile, %s\n",
                if (is.matrix(x$V)) "full covariance" else "per-time spread"))
  }
  # What the fit will condition on, resolved the same way .admMaterialise() resolves it.
  .bn <- .admStudyBandNames(x)
  if (!is.null(x$population)) {
    pn <- .admCovSpecNames(x$population)
    cat("  population", paste(pn, collapse = ", "), "\n")
    if (!is.null(x$ui)) {
      cvs <- .admAllCovs(x$ui)
      marg <- setdiff(pn, cvs)
      if (length(marg))
        cat("            ", paste(marg, collapse = ", "),
            " not in this model -> integrated over this source's distribution",
            " (between-study information only)\n", sep = "")
      # READ AT AN ASSERTED COEFFICIENT is the other way to be integrated over, and
      # the one a reader would otherwise have to work out: the model does
      # mention the covariate, so the line above says nothing about it.
      #
      # `by` IS NEITHER. .admStudyBandNames() removes its covariate from the
      # conditional set deliberately -- `by` pins it one level per study, so
      # there is nothing left to cut -- and subtracting that set alone then
      # labelled it "read at an asserted coefficient" for a model that plainly
      # estimates one, three lines above a `reported by` line saying otherwise.
      # The pre-flight print is where a transcription gets checked, and the
      # natural response was to go and add a coefficient the model already had.
      .fx <- setdiff(intersect(pn, cvs), c(.bn, x$by %||% character(0)))
      if (length(.fx))
        cat("            ", paste(.fx, collapse = ", "),
            " read at an asserted coefficient -> integrated over this source's",
            " distribution (no fitted effect to recover)\n", sep = "")
    }
  }
  # The two spans a source can state, resolved as the fit resolves them.
  .span <- function(r) paste(vapply(sort(as.numeric(unlist(r))), function(v)
    format(signif(v, 4)), ""), collapse = " - ")
  for (.cv in names(x[["range"]])) {
    .w <- x[[".kept"]][[.cv]]
    cat(sprintf("  enrolled  %s %s", .cv, .span(x[["range"]][[.cv]])),
        if (!is.null(.w))
          paste0("; its reported ", .w[["centre"]], " and ", .w[["spread"]],
                 " hold inside this range"),
        "\n", sep = "")
  }
  .sg <- tryCatch(.admStudySpan(x[["subgroup"]], .bn,
                                .admCovSpecNames(x$population), nm, "subgroup"),
                  error = function(e) NULL)
  for (.cv in names(.sg))
    cat(sprintf("  subgroup  %s %s", .cv, .span(.sg[[.cv]])),
        "; the part of the declared population inside it\n", sep = "")
  if (!is.null(x$at)) cat("  pinned at ",
    paste(sprintf("%s = %s", names(x$at), unlist(x$at)), collapse = ", "), "\n")
  if (!is.null(x$by))       cat("  reported by", x$by, "-> one study per level\n")
  if (length(.bn))
    cat("  within-study information on ", paste(.bn, collapse = ", "), "\n")
  # ...and NOT "on nothing" for a `by` source either: `by` is how this source
  # reports a covariate contrast, so the sentence is both false and a
  # contradiction of the line printed just above it.
  else if (!is.null(x$ui) && !is.null(x$population) && is.null(x$by))
    cat("  within-study information on  nothing -- this model estimated no ",
        "coefficient for a covariate this source describes\n", sep = "")
  invisible(x)
}

#' Collect the studies a meta-analysis draws on
#'
#' Takes [admStudy()] objects and names them. Names come from the argument names
#' where given, so `admStudies(smith2019, jones2021)` labels them by the objects
#' they were built as.
#'
#' Nothing is generated here either. The studies are materialised once, inside
#' the fit, so the whole specification stays cheap to build and inspect.
#'
#' `print()` lists the studies, what each can say about every covariate, and
#' what the set as a whole identifies.
#'
#' @param ... [admStudy()] objects, optionally named. Not used by `print()`.
#' @return An `admStudies` object, to pass as `studies` to any of
#'   [admControl()], [adghControl()], [adfoControl()] or [adirmcControl()].
#' @seealso [admStudy()], [admPopulation()].
#' @export
admStudies <- function(...) {
  a <- list(...)
  if (length(a) == 1L && inherits(a[[1L]], "admStudies")) return(a[[1L]])
  if (length(a) == 1L && is.list(a[[1L]]) && !inherits(a[[1L]], "admStudy"))
    a <- a[[1L]]
  ok <- vapply(a, inherits, logical(1), "admStudy")
  if (!all(ok))
    stop("admixr2: `admStudies()` takes admStudy() objects; element",
         if (sum(!ok) > 1L) "s " else " ",
         paste(which(!ok), collapse = ", "), " ",
         if (sum(!ok) > 1L) "are" else "is", " not one.", call. = FALSE)
  nms <- names(a)
  # Derive labels only when `...` directly contains the studies.
  auto <- if (length(a) == length(unwrapped <- as.list(substitute(list(...)))[-1L]))
    vapply(unwrapped, function(e) if (is.name(e)) as.character(e) else "",
           character(1))
  else rep("", length(a))
  if (is.null(nms)) nms <- rep("", length(a))
  nms[is.na(nms)] <- ""
  for (i in seq_along(a)) {
    if (!nzchar(nms[i])) nms[i] <- a[[i]]$label %||% auto[i]
    if (is.na(nms[i]) || !nzchar(nms[i])) nms[i] <- paste0("study", i)
    a[[i]]$label <- nms[i]
  }
  if (anyDuplicated(nms))
    stop("admixr2: study names must be unique; repeated: ",
         paste(sQuote(unique(nms[duplicated(nms)])), collapse = ", "), ".",
         call. = FALSE)
  structure(stats::setNames(a, nms), class = "admStudies")
}

#' @rdname admStudies
#' @param x An `admStudies` object.
#' @param model Optional analysis model, as passed to `nlmixr2()`. With it
#'   `print()` also lists, for every source given as a model, the declared
#'   correlations with a covariate that source's model omits and whether the
#'   fit will use them --- see the section on dependence in [admStudy()].
#' @export
print.admStudies <- function(x, model = NULL, ...) {
  .pub  <- function(s) !is.null(s$ui) && !isTRUE(s$simulated)
  n_src <- sum(vapply(x, .pub, logical(1)))
  n_sim <- sum(vapply(x, function(s) isTRUE(s$simulated), logical(1)))
  plural <- function(n, one, many) paste0(n, if (n == 1L) one else many)
  cat("admixr2 studies: ", length(x), "  (",
      plural(n_src, " published model, ", " published models, "),
      if (n_sim) plural(n_sim, " simulated trial, ", " simulated trials, "),
      length(x) - n_src - n_sim, " digitised)
", sep = "")
  for (nm in names(x)) {
    s <- x[[nm]]
    cat(sprintf("  %-14s %s  n = %-6s %d times%s
", nm,
                if (is.null(s$ui)) "data "
                else if (isTRUE(s$simulated)) "sim  " else "model", format(s$n),
                length(s$times), ""))
  }

  # Identifiability is a property of the complete study set.
  role <- function(s, cv) {
    cond <- .admStudyBandNames(s)
    if (cv %in% c(names(s[["at"]]), as.character(s[["by"]]))) "pinned"
    else if (cv %in% cond)                                    "within"
    else if (cv %in% .admCovSpecNames(s[["population"]]))     "between"
    else                                                      "-"
  }
  allcov <- unique(unlist(lapply(x, function(s)
    .admCovSpecNames(s[["population"]]))))
  if (length(allcov)) {
    cat("
covariate      ",
        paste(sprintf("%-10s", substr(names(x), 1L, 10L)), collapse = ""),
        "
", sep = "")
    flat <- character(0); fit_by <- character(0)
    for (cv in allcov) {
      r <- vapply(x, role, character(1), cv = cv)
      if (all(r %in% c("between", "-"))) {
        flat <- c(flat, cv)
        if (any(vapply(x, function(s)
              length(.admCovCoefThetas(s$ui, cv, s[["population"]])) > 0L,
              logical(1))))
          fit_by <- c(fit_by, cv)
      }
      cat(sprintf("  %-13s", cv), paste(sprintf("%-10s", r), collapse = ""),
          "
", sep = "")
    }
    cat("  within: the source's model estimated its effect (within-study",
        " information)
  between: integrated over the source's covariate",
        " distribution (between-study information only)
  pinned: held at",
        " a value by `at` or `by`
", sep = "")
    if (length(flat))
      cat("
NOTE: ", paste(sQuote(flat), collapse = ", "),
          if (length(flat) == 1L)
            " is informed by between-study information only, so its effect is"
          else
            " are informed by between-study information only, so their effects are",
          " identified ONLY by the differences BETWEEN sources -- no source",
          " carries within-study information to separate it from a random",
          " effect on the same parameter. Legitimate when the sources really",
          " do differ; a flat ridge when they do not, and a flat ridge",
          " converges to a confident wrong number rather than failing.",
          # This is derived, so there is nothing for the caller to set -- it
          # reports what the derivation found rather than suggesting a flag. A
          # source that FITTED the covariate carries within-study information.
          if (length(fit_by))
            paste0(" ", sQuote(fit_by[1L]),
                   " did fit it, so that source carries within-study",
                   " information on it; this warns because the others do",
                   " not.")
          else
            paste0(" No source fitted ",
                   if (length(flat) == 1L) "it" else "any of them",
                   ", so there is no within-study information and the effect",
                   " rests on the differences between sources and nothing",
                   " more."),
          "
", sep = "")
  }
  # Dependence of an omitted covariate, which only the analysis model can
  # settle: it is the one model that says where that covariate acts.
  .mdl <- if (is.null(model)) NULL
          else tryCatch(suppressMessages(rxode2::rxode2(model)),
                        error = function(e) NULL)
  if (!is.null(model) && is.null(.mdl))
    cat("
NOTE: `model` could not be read as a model, so the dependence",
        " between covariates is not shown.
", sep = "")
  if (!is.null(.mdl)) {
    .deps <- Filter(Negate(is.null), lapply(x, function(s)
      tryCatch(.admSourceDependence(s, .mdl)$pairs, error = function(e) NULL)))
    .ln <- c(
      if (length(.d <- .admDepLines(.deps, "dropped")))
        paste0("  set to zero  ", .d),
      if (length(.d <- .admDepLines(.deps, "carried")))
        paste0("  used         ", .d),
      if (length(.d <- .admDepLines(.deps, "declared", why = TRUE)))
        paste0("  used         ", .d),
      if (length(.d <- .admDepLines(.deps, "kept", why = TRUE)))
        paste0("  UNDECIDED    ", .d))
    if (length(.ln))
      cat("
declared correlation with a covariate the source's model omits
",
          paste(.ln, collapse = "
"), "
", sep = "")
    if (any(vapply(.deps, function(p) any(p$action == "kept"), logical(1))))
      cat("  An undecided correlation is used as declared. If the source's",
          " model does not carry it, set it to zero in that source's",
          " `population`.
", sep = "")
  } else if (is.null(model) && any(vapply(x, function(s) {
    if (is.null(s$ui)) return(FALSE)
    R <- tryCatch(.admCovDistCanon(s[["population"]])[["latentR"]],
                  error = function(e) NULL)
    pn <- .admCovSpecNames(s[["population"]])
    if (is.null(R) || !identical(dim(R), c(length(pn), length(pn))))
      return(FALSE)
    # a covariate this model omits that is itself correlated with another
    om <- which(!pn %in% .admAllCovs(s$ui))
    any(vapply(om, function(i) any(abs(R[i, -i]) > 1e-12), logical(1)))
  }, logical(1))))
    cat("
A source's model omits a correlated covariate. Whether its declared",
        " correlations are used depends on the analysis model:",
        " print(studies, model = <analysis model>) shows it.
", sep = "")
  src <- names(x)[vapply(x, .pub, logical(1))]
  if (length(src))
    cat("
NOTE: ", paste(sQuote(src), collapse = ", "),
        if (length(src) == 1L) " contributes as a published MODEL, weighted"
        else " contribute as published MODELS, weighted",
        " as if `n` patients had been sampled -- `n` sets RELATIVE WEIGHT",
        " against the other studies, not precision. No standard error is",
        " reported for a fit that includes one.
",
        sep = "")
  cat("
print() a single study to check its transcription.
")
  invisible(x)
}

# Materialise lazy specs once at the shared driver entry point.
## WHICH COVARIATES A SOURCE IS CONDITIONAL ON is a property of that source: its
## own model estimated their coefficients, so its paper reports a contrast along
## them. WHICH OF THEM ADMIXR2 HAS TO CUT INTO NODES is a different question,
## and the answer is: only the ones the ANALYSIS model can be moved by.
##
## `analysis_covs` is that narrowing, and it is exact rather than a saving with
## a cost. Measured at identical parameters, on a source conditional on CRCL and
## WT with an analysis model reading WT only:
##
##   both conditional        50 studies   OFV -3041.72602426
##   only WT conditional     10 studies   OFV -3041.72606427   diff -0.00004
##   only CRCL conditional   10 studies   OFV -3115.32302414   diff -73.59700
##
## Collapsing the direction the analysis CANNOT see costs four decimal places;
## collapsing one it can see costs 73.6. The invariance is exact rather than
## approximate -- against a fully marginal reference it is -0.158 at 3 nodes,
## +0.00003 at 5 and -0.00000001 at 9 -- because if a model's prediction does
## not move across a source's nodes, the mixture collapse those nodes reduce to
## is a sufficient statistic for it. That is the same law .admMixMoments()
## applies, so this is the exactly removable part of the work and nothing else.
.admMaterialise <- function(studies, analysis_covs = NULL, analysis_ui = NULL) {
  if (inherits(studies, "admStudies")) studies <- unclass(studies)
  if (!is.list(studies)) return(studies)
  spec <- vapply(studies, inherits, logical(1), "admStudy")
  if (!any(spec)) return(studies)
  out <- list()
  # WHICH admStudy() THE EMITTED STUDY CAME FROM, since the expansions rename:
  # `stratify` gives `<nm>_s1`, `by` gives `<nm>_<by><level>`. `.adm_source`
  # records the parent for the first only, so a `by` source's model was
  # reachable under no name -- see .admCovSrcBySource().
  .spec <- NULL; .iov_post <- NULL
  .deps <- list()
  add <- function(nm, value) {
    if (nm %in% names(out))
      stop("admixr2: materialising the studies produced duplicate name ",
           sQuote(nm), ". Rename the study whose `by` or `stratify` expansion ",
           "collides with it.", call. = FALSE)
    if (!is.null(.spec)) value[[".adm_spec"]] <- .spec
    if (!is.null(.iov_post)) value <- .iov_post(value)
    out[[nm]] <<- value
  }
  for (nm in names(studies)) {
    .spec <- nm
    .iov_post <- NULL                    # never inherited from the previous study
    s <- studies[[nm]]
    if (!inherits(s, "admStudy")) { add(nm, s); next }
    # A SIMULATED trial is generated exactly like a published model but drops
    # the model-source mark, so it is scored as n sampled patients, with SEs.
    # `gen` is used by every expansion below (bands, mult, by, plain).
    gen <- if (isTRUE(s$simulated)) .admDatagenSim else datagen
    .dk <- .admDoseKind(s$dose)
    ev  <- switch(.dk, ev = s$dose, amt = rxode2::et(amt = s$dose), NULL)
    # Occasion starts come from each EXPANDED study's concrete `ev` (a dose function or
    # dose bands only become event tables here), and the labels travel with the output
    # so a datagen() round trip still fits the same way.
    .occ <- s[["occasions"]]
    .lv  <- s[[".iov_levels"]] %||% sort(unique(.occ))
    # A published IOV SOURCE is generated against its OWN levels (`iov_s*`, local to the
    # occasions it observes); the ANALYSIS boundaries `iov_t*` use the model's levels and
    # are set on every emitted study from its final `ev`.
    iovfix <- function(spk) {
      if (!is.null(.occ))
        spk[["cov"]] <- .admIovCov(spk[["cov"]], s$times, .occ, s[["occasion_starts"]],
                                    sort(unique(.occ)), spk$ev, prefix = "iov_s")
      spk
    }
    if (!is.null(.occ)) .iov_post <- function(v) {
      v[["occasions"]] <- .occ; v[["occasion_starts"]] <- s[["occasion_starts"]]
      cv <- v[["cov"]]
      cv[grepl("^iov_s[0-9]+$", names(cv))] <- NULL
      v[["cov"]] <- .admIovCov(cv, v[["times"]] %||% s$times, .occ, s[["occasion_starts"]], .lv, v$ev)
      v
    }
    if (is.null(s$ui)) {
      # Digitised studies need no generation.
      g <- list(E = as.numeric(s$E), V = s$V, n = s$n, times = s$times,
                ev = ev, v_denom = s$v_denom)
      if (!is.null(s[["population"]])) g[["cov_dist"]] <- s[["population"]]
      if (!is.null(s[["at"]]))         g[["cov"]]      <- s[["at"]]
      add(nm, g)
      next
    }
    # A study written before `range` was applied at construction still
    # carries the span with an unbounded population; bound it now. One built
    # since has `.enrolled` margins already and is left as it is.
    if (!is.null(s[["range"]]) && !is.null(s[["population"]])) {
      s[["range"]] <- .admStudySpan(s[["range"]], .admStudyBandNames(s),
                                    .admCovSpecNames(s[["population"]]), nm, "range")
      s[["population"]] <- .admCovEnrol(s[["population"]], s[["range"]], nm)
    }
    # The dependence this source's model carries, decided before anything reads
    # the population: every expansion below conditions on it.
    .dep <- .admSourceDependence(s, analysis_ui)
    if (!is.null(.dep)) {
      s[["population"]] <- .dep$population
      .deps[[nm]] <- .dep$pairs
    }
    # Use exact indexing: `$cov` would partially match `cov_dist`.
    sp <- list(times = s$times, ev = ev, n = s$n)
    if (!is.null(s[["population"]])) sp[["cov_dist"]] <- s[["population"]]
    if (!is.null(s[["at"]]))         sp[["cov"]]      <- s[["at"]]
    sp <- iovfix(sp)
    # RESOLVED HERE, and nowhere else: what reaches datagen() is the set of
    # covariates this SOURCE estimated a coefficient for, narrowed to the ones
    # the ANALYSIS model reads -- see the note above for why the narrowing is
    # exact.
    # An explicit `stratify` on the SPEC still wins. It is not an `admStudy()`
    # argument and not a field of the object -- see the note in admStudy() --
    # but it stays an internal field that covStrata(), the internal callers and
    # a deliberately UNBANDED reference fit can set, and `FALSE` has to reach
    # the spec or the opt-out silently becomes its opposite.
    # TWO SETS. `.src` is what this SOURCE estimated a coefficient for, a
    # property of the paper; `.bn` is that narrowed to what the ANALYSIS model
    # reads, which is what gets cut into nodes. Only the cutting uses `.bn`.
    .src <- if (!is.null(s[["stratify"]])) s[["stratify"]]
            else .admStudyBandNames(s)
    .bn <- if (identical(.src, FALSE) || is.null(analysis_covs)) .src
           else intersect(.src, analysis_covs)
    # THE ANSWER REACHES THE SPEC EITHER WAY, `FALSE` included. An empty
    # conditional set used to record nothing, and .admExpandStrata() then
    # derived one of its own -- so a source that resolved to nothing came back
    # cut into nodes
    # anyway, and `stratify = FALSE` silently became its opposite.
    sp$stratify <- if (identical(.bn, FALSE) || !length(.bn)) FALSE else .bn
    # The ANALYSIS model, for the node design only. .admExpandStrata() needs it
    # to find the span the nodes sit on and this is the one place it is known;
    # it is dropped again once the strata are cut, so nothing downstream carries
    # a second ui around.
    if (!is.null(analysis_ui) && !identical(sp$stratify, FALSE))
      sp$.adm_ana_ui <- analysis_ui
    # OUTSIDE the branch, so the spec carries what the caller asked for however
    # the derivation came out. Copied only when something was conditional, a study
    # that resolved to nothing took the default 9 while its neighbour took the
    # caller's setting -- and `.adm_strata_nodes` varying between studies is
    # exactly what anova() refuses to compare across.
    if (!is.null(s$strata_nodes)) sp$strata_nodes <- s$strata_nodes
    # The enrolled span truncates the declared distribution WHATEVER becomes of
    # the covariate afterwards: strata cut from a conditional one are cut from
    # the truncated margin, and a marginal one is integrated over the truncated
    # margin. `range` says which patients the source had, and that is true
    # before admixr2 decides how to use them -- so this is deliberately outside
    # the conditioning branch above. An unnamed value still needs exactly one
    # covariate to be the range OF; otherwise there is nothing to attach it to.
    #
    # FROM `.src`, NOT `.bn`: which covariate an unnamed range belongs to is a
    # question about the SOURCE, asked before the analysis model has any say.
    # Narrowed, one `studies` object gave a source conditional on one covariate
    # a clean fit under a model reading it and a hard error under the null that
    # drops it -- the nested pair this exists for.
    #
    # `subgroup`, NOT `range`: a `range` was applied to the population when the
    # study was written down -- see .admCovEnrol() -- and leaves nothing to cut.
    if (!is.null(s[["subgroup"]]))
      sp$cov_range <- .admStudySpan(
        s[["subgroup"]], if (identical(.src, FALSE)) character(0) else .src,
        .admCovSpecNames(s[["population"]]), nm, "subgroup")
    # A DOSE RULE expands ONE source into one study per dose group, each with
    # its own `ev`, so the analysis model needs no dose rule.
    #
    # doseBands(): each band is a `cov_range` on the banded covariate,
    # intersected with any enrolled `range`, with `n` split by the band's share
    # of that span. Going through `cov_range` means the truncation, the joint
    # rebuild and the no-range warning are the code `range` already uses.
    if (identical(.dk, "bands")) {
      .bcv  <- s$dose[["covariate"]]
      .bbd  <- .admDoseBandTable(s$dose)
      .bcd  <- .admCovDistCanon(s$population)
      .bcdf <- .admCovCdfOf(.bcd[[.bcv]])
      # (the enrolled `range` bounds the margin itself, so a band outside it
      # holds nobody and is skipped like one outside a subgroup)
      .brng <- sort(as.numeric(sp$cov_range[[.bcv]] %||% s[["range"]][[.bcv]] %||%
                                 c(-Inf, Inf)))
      .pR   <- diff(.bcdf(.brng))
      # Truncating a margin is NOT conditioning on the band: the remapped
      # quantile keeps the full-range copula input, so a correlated remaining
      # covariate would not shift within the band. When the banded covariate
      # is correlated with anything, cut nodes over the band and condition the
      # rest on each (.admCovStrata() maps a band node back to the full latent).
      .R  <- .bcd[["latentR"]]
      .bi <- match(.bcv, .admCovSpecNames(.bcd))
      .bcorr <- !is.null(.R) && any(abs(.R[.bi, - .bi, drop = TRUE]) > 1e-12)
      .bstrat <- function(spk) {
        if (.bcorr)
          spk$stratify <- if (identical(spk$stratify, FALSE)) .bcv
                          else union(spk$stratify, .bcv)
        spk
      }
      # each band's share of n: the banded covariate's own, unless an enrolled
      # range on a covariate correlated with it moves patients between bands
      .spans <- lapply(seq_len(nrow(.bbd)), function(k)
        .admDoseBandSpan(s$dose, k, .brng))
      .in    <- !vapply(.spans, is.null, logical(1))
      .shr   <- .admDoseBandShares(.bcd, .bcv, .spans[.in], sp$cov_range)
      if (!is.null(.shr)) { .sh <- numeric(length(.spans)); .sh[.in] <- .shr }
      for (k in seq_len(nrow(.bbd))) {
        .span <- .spans[[k]]
        if (is.null(.span)) next          # band outside the enrolled span
        spb <- sp
        spb$n <- if (is.null(.shr)) s$n * diff(.bcdf(.span)) / .pR
                 else s$n * .sh[[k]]
        spb$cov_range <- utils::modifyList(as.list(sp$cov_range %||% list()),
                                           stats::setNames(list(.span), .bcv))
        # A band whose AMOUNT reads a covariate (`per = WT`, a function) is cut
        # into nodes inside the band, each with amt evaluated at the node: the
        # band edge stays exact and only the proportional covariate is nodal.
        .S <- .admDoseBandNodeSet(.bcd, s$dose, k)
        if (is.null(.S)) {
          spb$ev <- .admDoseBandEv(s$dose, k)
          spb <- .bstrat(iovfix(spb))
          g <- gen(stats::setNames(list(spb), paste0(nm, "_", .bcv, "b", k)),
                   model = s$ui, control = datagenControl(method = "gh"))
          for (kk in names(g)) add(kk, g[[kk]])
          next
        }
        stl <- .admCovStrata(s$population, .S, .admStrataNodes(s), warn_range = FALSE,
                             cov_range = spb$cov_range)
        kids <- .admDoseNodeSpecs(spb, stl, .S)
        for (i in seq_along(kids)) {
          spk <- kids[[i]]
          spk$ev <- .admDoseBandEv(s$dose, k, stl[[i]]$cov)
          spk <- iovfix(spk)
          # the banded covariate still varies inside the band when the nodes
          # did not pin it; it then conditions the rest exactly as above
          if (!.bcv %in% .S) spk <- .bstrat(spk)
          g <- gen(stats::setNames(list(spk), paste0(nm, "_", .bcv, "b", k, "m", i)),
                   model = s$ui, control = datagenControl(method = "gh"))
          for (kk in names(g)) add(kk, g[[kk]])
        }
      }
      next
    }
    # A dose FUNCTION of covariates (mg/kg, a capped dose, a formula): cut the
    # covariates it reads into strata nodes and give each node its own
    # amt = f(node), with its share of n -- the same "one study per group"
    # expansion as `by`, with each group's dose computed rather than looked up.
    if (identical(.dk, "fun")) {
      .fcv <- .admDoseCovs(s$dose)
      # the nodes admStudy() already cut to validate the dose, when the same
      stl <- if (identical(s[[".dose_strata"]]$key,
                           list(s$population, .fcv, .admStrataNodes(s),
                                sp$cov_range))) s[[".dose_strata"]]$strata
             else .admCovStrata(s$population, .fcv, .admStrataNodes(s), warn_range = FALSE,
                                cov_range = sp$cov_range)
      if (is.null(stl) || !length(stl))
        stop("admixr2: study '", nm, "': the dose function's covariates ",
             paste(sQuote(.fcv), collapse = ", "), " produced no nodes; ",
             "check their declared margins.", call. = FALSE)
      # the REMAINING covariates keep their distribution CONDITIONAL on the
      # node (the copula is conditioned, not dropped -- dropping would refuse
      # a correlated baseline table, and conditioning is exact)
      kids <- .admDoseNodeSpecs(sp, stl, .fcv)
      for (k in seq_along(stl)) {
        spk <- kids[[k]]
        spk$ev <- .admDoseEvAt(s$dose, stl[[k]]$cov)
        spk <- iovfix(spk)
        g <- gen(stats::setNames(list(spk),
                                 paste0(nm, "_", paste(.fcv, collapse = ""), "m", k)),
                 model = s$ui, control = datagenControl(method = "gh"))
        for (kk in names(g)) add(kk, g[[kk]])
      }
      next
    }
    # `by` creates one ordinary pinned study per reported level.
    if (!is.null(s$by)) {
      lv <- s$population[[s$by]][["values"]]
      if (is.null(lv))
        stop("admixr2: study '", nm, "': `by = \"", s$by, "\"` needs that ",
             "covariate declared with levels in `population`, e.g. ",
             s$by, " = c(male = 0.55).", call. = FALSE)
      pr <- s$population[[s$by]][["probs"]]
      pr <- if (is.null(pr)) rep(1 / length(lv), length(lv)) else pr / sum(pr)
      for (k in seq_along(lv)) {
        spk <- sp
        spk$n   <- s$n * pr[k]
        spk[["cov"]] <- c(sp[["cov"]], stats::setNames(list(lv[k]), s$by))
        spk$cov_dist <- .admCovDropMargin(s$population, s$by)
        g <- gen(stats::setNames(list(spk), paste0(nm, "_", s$by, lv[k])),
                     model = s$ui, control = datagenControl(method = "gh"))
        # `by` plus `stratify` may yield several nodes per level.
        for (kk in names(g)) add(kk, g[[kk]])
      }
      next
    }
    g <- gen(stats::setNames(list(sp), nm), model = s$ui,
                 control = datagenControl(method = "gh"))
    for (k in names(g)) add(k, g[[k]])
  }
  .admDepReport(.deps)
  out
}

# Covariates this source's model ESTIMATED a coefficient for, and whose
# distribution it also declares -- the ones conditioning can extract a contrast from.
#
# Read by .admMaterialise() at fit time and by print.admStudy() beforehand, so
# what a study prints is what the fit does. Without the second reader a study
# printed every covariate as marginal and then came back conditional.
.admStudyBandNames <- function(s) {
  st <- s[["stratify"]]
  if (identical(st, FALSE)) return(character(0))
  if (!is.null(st) && !isTRUE(st)) return(as.character(st))
  if (is.null(s$ui)) return(character(0))
  # `by` IS RESOLVED HERE, not at the call site, so print() cannot claim a
  # covariate the fit will not cut on: `by` pins its covariate one level per
  # study, each level's `population` stops declaring it, and there is nothing
  # left to cut. Resolved in .admMaterialise() alone, a source with
  # `by = "SEX"` whose model estimates a sex effect printed "conditional on
  # SEX" and then came back from the fit with SEX pinned instead.
  # ESTIMATED, not merely READ, which is the rule the man page states and the
  # one `stratify = TRUE` has always enforced. A covariate the model reads at an
  # ASSERTED coefficient -- weight at a fixed allometric exponent -- carries no
  # fitted effect to recover: conditioning on it buys nodes and no evidence, and
  # credits the source with information it never earned. One the population
  # declares and the model never mentions is marginal; one the model estimates
  # but the population never described has no distribution to condition on.
  cvs <- intersect(.admCovSpecNames(s[["population"]]),
                   .admAllCovs(s$ui))
  if (!length(cvs)) return(character(0))
  cvs <- setdiff(cvs, s[["by"]] %||% character(0))
  if (!length(cvs)) return(character(0))
  cvs[vapply(cvs, function(cv) length(tryCatch(
    .admCovCoefThetas(s$ui, cv, s[["population"]]),
    error = function(e) character(0))) > 0L, logical(1))]
}
