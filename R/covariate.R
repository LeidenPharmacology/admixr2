# Covariate marginalisation for aggregate data modelling
#
# A study's subjects span a distribution of covariate values (`cov_dist`), and
# the aggregate (E, V) it reports is MARGINAL over it:
#
#   mu = E_{a,eta}[f]        V = Cov_{a,eta}(f) + residual
#
# Covariate-induced between-subject variability belongs INSIDE V_pred. Two paths
# compute those moments -- general per-row/product-grid ("rows") and shift
# ("shift") -- chosen per study by .admCheckCovariates().
#
# THE RULE: a block's PREDICTION must integrate over the same covariate
# distribution its DATA were aggregated over. Fit stratum summaries as
# ordinary studies with their own `n` and `cov_dist` -- NOT `cov`, a POINT
# value that plugs the stratum mean into a relation that's only affine if
# you're lucky (the ecological plug-in, biasing upward).

# Append this study's covariate columns to an rxSolve params frame. Returns
# `mat` unchanged when there is nothing to add.
#
# ONLY names present in `cov_s` are added -- a blanket 0-fill clobbered
# hard-coded model constants and handed an ESTIMATED boxCox/yeoJohnson
# lambda = 0. Named .adm* since the daemon payload regex requires it.
.admCovCols <- function(mat, mod_params, cov_s, cov_rows = NULL) {
  # PER-ROW values (general path): each simulated subject carries its own covariate.
  if (!is.null(cov_rows)) {
    nms <- setdiff(intersect(colnames(cov_rows), mod_params), colnames(mat))
    if (nrow(cov_rows) != nrow(mat))
      stop(".admCovCols: cov_rows has ", nrow(cov_rows), " rows but the params ",
           "frame has ", nrow(mat), ". Recycling here would hand subjects the ",
           "wrong covariate values silently.", call. = FALSE)
    if (length(nms)) {
      add <- as.matrix(cov_rows[, nms, drop = FALSE])
      mat <- if (is.data.frame(mat))
        cbind(mat, as.data.frame(add, check.names = FALSE)) else cbind(mat, add)
    }
    # ... and then FALL THROUGH to the fixed values: a study may declare a
    # distribution for one covariate and a constant for another.
    cov_s <- cov_s[setdiff(names(cov_s), colnames(cov_rows))]
  }
  if (is.null(cov_s) || length(cov_s) == 0L) return(mat)
  nms <- setdiff(intersect(names(cov_s), mod_params), colnames(mat))
  if (length(nms) == 0L) return(mat)
  add <- matrix(rep(as.numeric(unlist(cov_s[nms], use.names = FALSE)),
                    each = nrow(mat)),
                nrow(mat), length(nms), dimnames = list(NULL, nms))
  if (is.data.frame(mat)) cbind(mat, as.data.frame(add, check.names = FALSE))
  else                    cbind(mat, add)
}

# Covariate columns for a params frame that stacks `n_blk` blocks of `n_sim` rows, each block a PERTURBATION
# OF THE SAME SUBJECTS (the finite-difference frames in .admGrad). Tiled per block so every block sees the
# same subjects' covariates -- the wrong stride would turn the gradient into noise.
.admCovColsTiled <- function(mat, mod_params, s, n_sim, n_blk) {
  cr <- s[["cov_rows"]]
  if (!is.null(cr)) cr <- cr[rep(seq_len(n_sim), times = n_blk), , drop = FALSE]
  .admCovCols(mat, mod_params, s[["cov"]], cr)
}

# Attach per-row covariate values to a study for the GENERAL path. Returns the study unchanged on the shift
# path (where the covariate is held at its reference and its whole effect rides in the shifted eta column) and
# when no distribution is declared.
.admStudyCovRows <- function(s, pinfo, n_row) {
  if (!identical(s$.adm_cov_path, "rows")) return(s)
  # THE FULL PRODUCT DRAW, ALWAYS -- deliberately, and not for want of a cheaper one.
  # Draws depend only on `cov_dist`, preserving common random numbers across parameter perturbations.
  if (is.function(s$cov_dist[["joint"]])) {
    s$cov_rows <- .admCovRowsFor(s$cov_dist, n_row, pinfo$n_eta)
    return(s)
  }
  key <- digest::digest(list(s$cov_dist, n_row, pinfo$n_eta))
  hit <- .adm_covrows_env[[key]]
  if (is.null(hit)) {
    # A plain bound so a long session fitting many models cannot grow it without limit.
    if (length(ls(.adm_covrows_env, all.names = TRUE)) > .ADM_COVROWS_CACHE_MAX)
      rm(list = ls(.adm_covrows_env, all.names = TRUE), envir = .adm_covrows_env)
    hit <- .admCovRowsFor(s$cov_dist, n_row, pinfo$n_eta)
    .adm_covrows_env[[key]] <- hit
  }
  s$cov_rows <- hit
  s
}

# Memo for the covariate row draws. An ENVIRONMENT, so it is caught by the generic is.environment() filter that
# keeps the daemon payload from shipping the parent's caches -- each worker keeps its own, which is what you
# want since the draw is cheap to rebuild and heavy to send.
.ADM_COVROWS_CACHE_MAX <- 64L
.adm_covrows_env <- new.env(parent = emptyenv())

# Refuse `cov_dist` for an estimator that has no covariate path.

# Silence here is the dangerous outcome, not an error: every study carries a covariate VALUE as well (derived
# from the distribution when not given), so an unwired estimator does not fail -- it solves at the covariate
# mean and reports a fit whose omega has quietly absorbed the covariate spread (0.30 -> 0.44, measured).
.admRefuseCovariates <- function(studies, est) {
  # A fully stratified study still carries a cov_dist, but only of point specs -- there is nothing to
  # marginalise, so nothing for adfo or adirmc to refuse.
  has <- vapply(studies, function(s)
    !is.null(s[["cov_dist"]]) && !.admCovDistDegenerate(s[["cov_dist"]]),
    logical(1))
  if (!any(has)) return(invisible(NULL))
  stop("admixr2: `", est, "` does not support covariate marginalisation. ",
       "Stud", if (sum(has) > 1L) "ies " else "y ",
       paste(sQuote(names(studies)[has]), collapse = ", "),
       " declare(s) `cov_dist`. Use `admc` or `adgh`, both of which integrate ",
       "the covariate distribution -- dependent ones included; running here ",
       "would silently solve at the covariate mean and inflate omega instead.",
       call. = FALSE)
}

# A MARGINALISED DISCRETE COVARIATE WITH NO CONTRAST IS NOT IDENTIFIED, and it fails silently -- an
# ordinary-looking coefficient, finite SE and all. Marginalising it leaves its effect visible only through the
# MIXTURE it induces (level probabilities shift E, spread between levels adds to V), exactly what a random
# effect on the same parameter does -- so where the level distribution is the SAME in every study there is no
# between-study contrast to break the confounding. The remedy is cheap: stratify on it (`stratify = TRUE`).

# Does a random effect reach the same parameter this covariate modulates?
#
# Followed TRANSITIVELY, because a model routinely splits the two apart:
#   cl0 <- exp(tcl + eta.cl)
#   cl  <- cl0 * exp(bsex * SEX)
# is the same confounding as writing them on one line. Anything unparseable answers TRUE -- the caller only
# warns, and the failure this guards is silent.
.admCovMeetsEta <- function(ui, cov) {
  lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  ini <- tryCatch(ui$iniDf,   error = function(e) NULL)
  if (is.null(lst) || is.null(ini)) return(TRUE)
  etas <- unique(stats::na.omit(ini$name[!is.na(ini$neta1)]))
  if (!length(etas)) return(FALSE)
  asg <- Filter(function(e) is.call(e) && length(e) == 3L &&
                  as.character(e[[1L]]) %in% c("<-", "=") && is.name(e[[2L]]),
                lst)
  carry <- etas
  repeat {
    add <- character(0)
    for (e in asg) {
      v <- all.vars(e[[3L]])
      if (any(v %in% carry) && !as.character(e[[2L]]) %in% carry)
        add <- c(add, as.character(e[[2L]]))
    }
    if (!length(add)) break
    carry <- c(carry, add)
  }
  for (e in asg) {
    v <- all.vars(e[[3L]])
    if (cov %in% v && (any(v %in% carry) ||
                       as.character(e[[2L]]) %in% carry)) return(TRUE)
  }
  FALSE
}

.admCovDiscContrast <- function(.ui, studies, nms_has) {
  lvl <- function(sp) {
    p <- sp[["probs"]]
    if (is.null(p)) p <- rep(1, length(sp[["values"]]))
    paste(sprintf("%.10g", c(as.numeric(sp[["values"]]),
                             as.numeric(p) / sum(p))), collapse = "|")
  }
  seen <- list()
  for (nm in nms_has) {
    cd <- studies[[nm]]$cov_dist
    for (cv in .admCovSpecNames(cd)) {
      if (is.null(cd[[cv]][["values"]])) next
      seen[[cv]] <- c(seen[[cv]], lvl(cd[[cv]]))
    }
  }
  if (!length(seen)) return(invisible(NULL))
  # A study that PINS the covariate at a value carries a contrast in it, and so does one that never declares
  # it -- both are a different design point.
  for (cv in names(seen)) {
    pinned <- unique(unlist(lapply(studies, function(s) {
      v <- .admCovOne(s, cv)
      if (is.null(v) || is.null(s$cov_dist) ||
          !is.null(s$cov_dist[[cv]][["values"]])) NULL else
        sprintf("%.10g", as.numeric(v)) })))
    if (length(unique(seen[[cv]])) > 1L || length(pinned) ||
        length(seen[[cv]]) < length(studies)) next
    est <- tryCatch(length(.admCovCoefThetas(.ui, cv, NULL)) > 0L,
                    error = function(e) TRUE)
    if (!isTRUE(est)) next
    # The confounding needs a PARTNER. Where no random effect reaches the parameter the covariate modulates, the
    # mixture is the only thing putting spread on it and the coefficient is identified from V after all.
    if (!isTRUE(.admCovMeetsEta(.ui, cv))) next
    warning("admixr2: '", cv, "' is a DISCRETE covariate whose coefficient ",
            "this model estimates, but every study integrates over it with ",
            "the same level distribution, so nothing in the data separates ",
            "its effect from a random effect on the same parameter. The ",
            "coefficient will still be reported, and it will look converged: ",
            "measured on one source, the objective moves 0.019 units across ",
            "its whole range and the optimizer settled at -0.059 against a ",
            "truth of +0.150.\n",
            "  A SOURCE THAT ESTIMATED IT would carry within-study information ",
            "on it: admixr2 derives that from each source's own ",
            "model, so nothing here is a setting to change -- it is saying ",
            "that no source in this fit reports an effect of ",
            sQuote(cv), ". Enter one that does, as its published model, or ",
            "give a reported subgroup with `admStudy(at = )` or `by = `.\n",
            "  Or fix() the coefficient, if every source asserted it rather ",
            "than estimating it: a discrete covariate needs no quadrature ",
            "nodes, so a source with within-study information on it costs one ",
            "study per level and nothing else.", call. = FALSE)
  }
  invisible(NULL)
}

# Is there anything left to MARGINALISE, or is every margin a point?
#
# .admExpandStrata() gives each stratum a cov_dist carrying the stratified covariates as degenerate point specs,
# so asking `!is.null(cov_dist)` alone reports "this study marginalises" for a study that marginalises nothing.
.admCovDistDegenerate <- function(cd) {
  nm <- .admCovSpecNames(cd)
  length(nm) > 0L &&
    all(vapply(nm, function(k) isTRUE(cd[[k]][[".point"]]), logical(1)))
}

# How many of `cn` actually HAVE AN AXIS -- the same `.point` test, per margin.
#
# A degenerate margin gets ONE node (see .admCovNodesFor), so counting it as a
# dimension is wrong in both directions at once: it inflates the per-direction
# node cap (pc/r axes absorbed per direction), and it inflates cov_nodes^pc, the
# product grid the reductions are priced against.
.admCovNonPoint <- function(cd, cn)
  sum(!vapply(cn, function(k) isTRUE(cd[[k]][[".point"]]), logical(1)))

# `cov` as a LIST, on every study.
#
# `cov` is documented as name -> value, and a named NUMERIC VECTOR is the natural way to write that -- but for
# an atomic vector `x[["absent"]]` is an ERROR where a list returns NULL, and every consumer asks "does this
# study pin covariate cv?" with `[[ ]]`.

# Does this covariate reach the model anywhere the probes cannot see?
#
# .admCovCollapse, .admJointCollapse and .admShiftSpec all decide which lines read a covariate by scanning
# TOP-LEVEL ASSIGNMENTS; an `if()` is neither an assignment nor headed by one, so a covariate read only inside
# a branch (e.g. `if (CRCL < 30) fr <- 0.5 else fr <- 1`) is invisible to all three, and the collapse gets
# admitted with CRCL pinned at its median. Refuse and fall back to the ordinary product grid instead.
.admCovInBranch <- function(lst, covs) {
  if (is.null(lst) || !length(covs)) return(FALSE)
  for (e in lst) {
    if (!length(e)) next
    .asgn <- is.call(e) && length(e) == 3L &&
      as.character(e[[1L]])[1L] %in% c("<-", "=")
    if (.asgn) next
    if (any(covs %in% all.vars(e))) return(TRUE)
  }
  FALSE
}

# ONE covariate's pinned value on a study, whatever shape `cov` is in.
#
# `cov` is documented as "a list or a named numeric vector", and admStudy(at =)
# accepts the vector form -- but `c(WT = 70)[["CRCL"]]` is a SUBSCRIPT ERROR
# where a list returns NULL. .admCovAsList() normalises the whole set, and it
# runs inside .admCheckCovariates(), which returns early when no study declares
# a `cov_dist` -- so the plot path could reach a raw vector and the error took
# out the whole of plot(fit), for fits that drew fine before the covariate
# panels existed.
.admCovOne <- function(s, cv) {
  v <- s[["cov"]]
  if (is.null(v)) return(NULL)
  if (!is.list(v)) {
    nm <- names(v)
    if (is.null(nm) || !cv %in% nm) return(NULL)
    return(unname(v[[which(nm == cv)[1L]]]))
  }
  v[[cv]]
}

.admCovAsList <- function(studies) {
  lapply(studies, function(s) {
    if (is.list(s) && !is.null(s[["cov"]]) && !is.list(s[["cov"]]))
      s[["cov"]] <- as.list(s[["cov"]])
    s
  })
}

# WHICH covariate design governs a study, in the exact priority .adghGrid's
# dispatch resolves it in: joint beats `cov_integration = "sparse"` beats the
# covariate-only collapse beats the plain grid. Pure in (s, pinfo), no
# re-aim, for any consumer that only needs to know WHICH design is active.
#
# .adghGrid's own dispatch is NOT rewritten to call this (hottest path,
# already inlines the same order); this exists so a second consumer never
# drifts from it.
.admCovKind <- function(s, pinfo) {
  if (is.null(s) || is.null(s[["cov_dist"]])) return("rows")
  if (!is.null(s[[".adm_cov_joint"]])) return("joint")
  if (identical(pinfo$cov_integration %||% "on", "sparse")) return("sparse")
  if (!is.null(s[[".adm_cov_collapse"]])) return("collapse")
  "grid"
}

# `est` goes LAST, and defaults to NULL meaning "build everything" -- the historical behaviour, which every
# Tier-1 mock and direct call relies on.
.admCheckCovariates <- function(.ui, pinfo, studies, est = NULL) {
  has <- vapply(studies, function(s) !is.null(s$cov_dist), logical(1))
  if (!any(has)) return(studies)
  bad <- function(...) stop("admixr2: ", ..., call. = FALSE)
  # Which studies OPTED IN, recorded before any margin is dropped. Dropping the
  # last unread margin empties `cov_dist`, and the "does not describe covariate"
  # check at the end has to keep applying to such a study -- that check is what
  # catches a mistyped covariate name now that an unread one is no longer
  # refused where it is written.
  opted <- has

  covs <- .admAllCovs(.ui)

  # Covariates the model never reads come off the design. See .admCovDistDrop
  # for why that is exact rather than an approximation.
  .dropped <- character(0)
  for (nm in names(studies)[has]) {
    cd     <- studies[[nm]]$cov_dist
    unread <- setdiff(.admCovSpecNames(cd), covs)
    if (!length(unread)) next
    # A sampler the USER wrote is opaque, so an unread margin cannot be taken out
    # from under it. One admixr2 built from declared margins (`jointOwn`) is
    # rebuilt instead.
    #
    # A CONDITIONAL SOURCE'S SAMPLER IS THE THIRD CASE, and it reaches here now that
    # conditioning is derived rather than asked for: .admExpandStrata() builds a
    # joint for a stratum whenever conditioning couples the latent blocks, and
    # does not mark it `jointOwn`. Refusing there breaks the nested comparison a
    # covariate test is made of -- the full model reads the covariate, the null
    # model does not, and the null fit died on a sampler admixr2 wrote itself.
    #
    # It is safe when every unread margin is a POINT, which a conditional covariate
    # is: the stratum's conditional sample was drawn CONDITIONAL on that value,
    # so removing the margin cannot change the dependence among the ones that
    # remain. The sampler is wrapped to stop emitting those columns rather than
    # rebuilt -- 0.5 stands in for a point margin's uniform because a point
    # spec's quantile is that value whatever you ask for.
    .cdc <- .admCovDistCanon(cd)
    .rebuild <- is.function(.cdc[["joint"]]) && !isTRUE(.cdc[["jointOwn"]])
    # KEPT for inspection, as .adm_cov_collapse is: the drop is right for the
    # objective and wrong to forget. The commonest reason a model does not read
    # a covariate the population declares is that the analyst LEFT IT OUT, and
    # the question then is whether it belonged -- which the between-study
    # residual panel answers by plotting against it. Discarding the spec makes
    # that plot unbuildable for exactly the covariate it is wanted for, and the
    # study's `cov` value alone cannot stand in: it is a single number where the
    # source described a distribution, and nothing left would say which it was.
    studies[[nm]]$.adm_cov_dropped <-
      utils::modifyList(studies[[nm]][[".adm_cov_dropped"]] %||% list(),
                        .admCovDistCanon(cd)[unread])
    # THE DROP GOES FIRST. It used to run at the end of the iteration, built
    # from `cd` -- the snapshot taken before the rebuild below -- so every write
    # the rebuild made was overwritten by a spec derived from the pre-rebuild
    # state, and .admCovDistDrop() NULLs `joint` itself. The rebuild was dead
    # code: two correlated conditional margins surviving the drop were then
    # drawn INDEPENDENTLY from their own empirical quantile specs, silently
    # losing the dependence the stratum sample encoded.
    studies[[nm]]$cov_dist <- .admCovDistDrop(cd, unread)
    if (.rebuild && !is.null(studies[[nm]]$cov_dist)) {
      # Rebuildable when admixr2 built it and kept the sample. Anything else
      # is a sampler we did not write and cannot see into.
      if (is.null(cd[[".adm_strata_joint"]]))
        bad("study '", nm, "' declares `cov_dist` for ",
            paste(sQuote(unread), collapse = ", "),
            ", which the model never reads, inside a user-supplied `joint` ",
            "sampler. Marginalising it out would change the dependence among ",
            "the margins that remain, so declare those explicitly instead. ",
            "Model covariates: ",
            if (length(covs)) paste(covs, collapse = ", ") else "(none)", ".")
      .keep <- .admCovSpecNames(studies[[nm]]$cov_dist)
      .sj   <- cd[[".adm_strata_joint"]]
      .cn2  <- setdiff(.sj$cn, unread)
      if (!length(.cn2)) {
        # Nothing correlated is left to couple: the remaining margins are
        # exact on their own specs, so the sampler goes entirely.
        studies[[nm]]$cov_dist[["joint"]]   <- NULL
        studies[[nm]]$cov_dist[["jointOwn"]] <- NULL
        # AND NO `discExact`: it names the margins a sampler maps from their
        # own uniform, and the sampler was just deleted. Inert today, but a
        # later canon rebuilding a copula from `cor` would enumerate margins it
        # does not pass through -- what the stop() further down guards against.
        studies[[nm]]$cov_dist[["discExact"]] <- NULL
      } else {
        studies[[nm]]$cov_dist[["joint"]] <- .admStrataJoint(
          .sj$X[, .cn2, drop = FALSE], .keep, .cn2,
          studies[[nm]]$cov_dist[.keep])
        # NOT `jointOwn`. The drop re-canonised the surviving margins and may
        # have derived a copula sampler from their correlation submatrix; this
        # replaces it with the stratum's own conditional sample, which is not
        # rebuildable from `cor` and must not be labelled as if it were.
        studies[[nm]]$cov_dist[["jointOwn"]] <- NULL
        # `discExact` NAMES THE MARGINS THE SAMPLER MAPS FROM THEIR OWN
        # UNIFORM, which for the rebuilt sampler is everything outside the
        # conditional sample -- exactly as .admCovStrata() sets it to
        # setdiff(nk, cn). Intersecting the value already on the spec could
        # only ever give character(0): .admCovDistDrop() NULLs `discExact`, and
        # the canon re-derives it only when it builds a copula from `cor`,
        # which a stratum from the sampled branch has none of. A discrete
        # margin then lost its exact enumeration and the stratum fell back to
        # the equal-weight pool -- 4096 rows and, as the note there says,
        # curvature manufactured in a coefficient that is not identified at
        # all. Silently.
        studies[[nm]]$cov_dist[["discExact"]] <- setdiff(.keep, .cn2)
      }
      studies[[nm]]$cov_dist[[".adm_strata_joint"]] <-
        if (length(.cn2)) list(X = .sj$X[, .cn2, drop = FALSE], cn = .cn2)
    }
    .dropped <- union(.dropped, unread)
  }
  if (length(.dropped)) {
    .pl <- length(.dropped) > 1L
    message("admixr2: ", paste(sQuote(.dropped), collapse = ", "),
            if (.pl) " are" else " is", " declared by a study but not read by ",
            "the model. Integrating over ", if (.pl) "them" else "it",
            " cannot change the prediction, so ", if (.pl) "they are" else "it is",
            " left off the design.")
    # NO early return when this empties every design: the missing-covariate
    # check below still has to run over the studies that opted in.
    has <- vapply(studies, function(s) !is.null(s$cov_dist), logical(1))
  }

  # Expand the friendly grammar ONCE, before anything routes on it: `cor` becomes a `joint` sampler, and every
  # downstream consumer (the per-row draws, the product grid, the Taylor design, the shift grid) reads `joint`
  # rather than the margins. Expanding later would let a path integrate margins whose correlation it had
  # silently dropped.
  for (nm in names(studies)[has])
    studies[[nm]]$cov_dist <- .admCovDistCanon(studies[[nm]]$cov_dist)
  # A JOINT unit has no per-row covariate path -- the shared-eta solve produces one prediction set for every
  # output at once -- so marginalising over a covariate would silently solve at its mean. Refused HERE, at
  # admission, rather than only inside .adghMomentsJoint: that refusal sits on the NLL path, so a fit could
  # converge and then fail at the covariance, or take a route that never asks.
  .jt <- vapply(studies[has], function(s) isTRUE(s$is_joint), logical(1))
  if (any(.jt))
    stop("admixr2: covariate marginalisation is not supported for a JOINT ",
         "(same-subject, multi-output) unit -- study ",
         paste(sQuote(names(studies)[has][.jt]), collapse = ", "),
         ". The shared-eta joint solve has no per-row covariate path, so this ",
         "would silently solve at the covariate mean.", call. = FALSE)
  # A DESIGN IS A PROPERTY OF QUADRATURE, and admc has none: it samples through .admCovRowsFor, deterministic
  # in `cov_dist` alone, so admc reads none of .adm_cov_sparse / .adm_cov_collapse / .adm_cov_joint.
  .no_design <- identical(est, "admc")
  studies <- .admCovAsList(studies)      # BEFORE anything reads cov[[...]]
  .admCovDiscContrast(.ui, studies, names(studies)[has])

  for (nm in names(studies)[has]) {
    cd <- studies[[nm]]$cov_dist
    # `rho` and `Sigma` are metadata siblings of the covariate specs, not covariates. Looping over them made a
    # correlated spec fail with "declares cov_dist for 'rho', which the model never reads" -- a message
    # pointing at the wrong thing.
    # Every name reaching here is read by the model: the unread ones were taken
    # off the design above.
    for (cv in .admCovSpecNames(cd)) {
      sp <- cd[[cv]]
      if (!is.list(sp)) bad("`cov_dist` for '", cv, "' must be a list.")
      normal <- !is.null(sp$mu) && !is.null(sp$sd) &&
                is.finite(sp$mu) && is.finite(sp$sd) && sp$sd > 0
      lnorm  <- !is.null(sp$meanlog) && !is.null(sp$sdlog) &&
                is.finite(sp$meanlog) && is.finite(sp$sdlog) && sp$sdlog > 0
      disc   <- !is.null(sp$values) && length(sp$values) > 0L &&
                all(is.finite(sp$values))
      # A DROPPED LEVEL IS A TYPO THAT TWO ESTIMATORS READ DIFFERENTLY. values = c(0, 1, 2) with probs =
      # c(0.5, 0.5): admc's .admCovQuantile renormalises over 2 entries, so level 2 is UNREACHABLE; adgh's
      # .admCovNodesFor returns 3 nodes against 2 weights, which .admCovGrid recycles into a UNIFORM 3-level
      # covariate. Both finite, both plausible, neither the declared distribution.
      if (disc && !is.null(sp$probs)) {
        if (length(sp$probs) != length(sp$values))
          bad("`cov_dist` for '", cv, "' in study '", nm, "' gives ",
              length(sp$values), " `values` but ", length(sp$probs),
              " `probs`. Give one probability per level.")
        if (!all(is.finite(sp$probs)) || any(sp$probs < 0) || !sum(sp$probs) > 0)
          bad("`cov_dist` for '", cv, "' in study '", nm, "' has `probs` that ",
              "are not non-negative and summing to something positive.")
      }
      userq  <- is.function(sp$quantile)
      if (!(normal || lnorm || disc || userq))
        bad("`cov_dist` for '", cv, "' in study '", nm, "' is not a supported ",
            "distribution. Give one of: `mu`+`sd` (normal), `meanlog`+`sdlog` ",
            "(lognormal), `values`(+`probs`) (discrete/categorical), or ",
            "`quantile` (a function of a uniform).")

      # Fill the solve value from the distribution when the study omits it.
      if (is.null(studies[[nm]][["cov"]][[cv]])) {
        m <- .admCovMeanOf(sp)
        if (!is.null(m) && is.finite(m)) studies[[nm]][["cov"]][[cv]] <- m
      }
    }

    # THE DEFAULT PATH IS "rows": every simulated subject (admc) or grid point (adgh) carries its own covariate
    # value, so rxode2 evaluates the whole model and the gradient needs no new chain rule (covariate is DATA, a
    # per-row params column). Fallback for every refusal below, so a refusal costs solve rows, never accuracy.

    studies[[nm]]$.adm_cov_path <- "rows"

    # cov_integration = "sparse" replaces the product grid on the "rows" path only. Its refusals are properties
    # of `cov_dist` alone, so build the grid once HERE, where the message can name the study, rather than
    # letting the first objective evaluation error out mid-fit.
    if (identical(studies[[nm]]$.adm_cov_path, "rows") &&
        identical(pinfo$cov_integration %||% "on", "sparse") &&
        !.no_design) {
      .sg <- tryCatch(.admCovSparseGrid(cd, pinfo$cov_sparse_level %||% 3L,
                                        pinfo$cov_nodes %||% 7L),
                      error = function(e) conditionMessage(e))
      if (is.character(.sg))
        bad("study '", nm, "': ", sub("^admixr2: ", "", .sg))
      # KEEP it: a pure function of `cov_dist` and level, both DATA, but .adghGrid runs inside the objective.
      # Numeric only (no closures), so it serialises to a restart worker by value.
      studies[[nm]]$.adm_cov_sparse <- .sg
    }
  }

# DIMENSION COLLAPSE. Where covariates reach the model through a single scalar -- p covariates on one
# parameter, the allometric case -- the integral is ONE-dimensional, and the product grid was integrating it
# in p. THE REDUCTIONS, in the order tried: joint collapse subsumes the covariate collapse and adds the eta
# block, so it is preferred where it admits; the covariate collapse takes what's left. Both are exact and
# verify against the product grid they replace. A study qualifying for neither takes the full grid.
  for (nm in names(studies)) {
    s_nm <- studies[[nm]]
    if (is.null(s_nm[["cov_dist"]])) next
    if (!identical(pinfo$cov_integration %||% "on", "on")) next
    if (.no_design) next
    .co <- tryCatch(.admCovCollapse(.ui, pinfo, s_nm[["cov_dist"]],
                                    pinfo$cov_nodes %||% 7L,
                                    cov_fixed = s_nm[["cov"]]),
                    error = function(e) NULL)
    # Computed, not yet attached: the reduction the study ends up using isn't known until the joint collapse
    # is tried below. JOINT: etas are latent normal directions too, and where an eta and a covariate index
    # reach the model through the same sum they are ONE direction; preferred over the plain covariate collapse
    # where it holds. adgh only -- admc reaches its etas through .admMakeZ instead.
    if (pinfo$n_eta > 0L && !isTRUE(s_nm$is_joint)) {
      .jc <- tryCatch({
        .j0 <- .admJointCollapse(.ui, pinfo, s_nm[["cov_dist"]],
                                 pinfo$cov_nodes %||% 7L,
                                 cov_fixed = s_nm[["cov"]],
                                 eta_nodes = pinfo$n_nodes %||% 5L)
        .p0 <- .admBuildOptVec(pinfo)$p0
        .pr <- .admUnpack(.p0, pinfo)
        .admJointAdmit(.j0, .admShiftStruct(pinfo, .pr$struct), .pr$L)
      }, error = function(e) NULL)
      # AND IT MUST BE CHEAPER THAN WHAT IT REPLACES. Subsuming the covariate collapse on RANK doesn't make it
      # cheaper: where the latents share no directions the joint rank is the whole latent dimension (measured:
      # 3 etas with 2 covariates elsewhere is 3.75x WORSE). The alternative is the eta grid crossed with
      # whatever covariate design would otherwise be used.
      if (!is.null(.jc)) {
        .alt <- (pinfo$n_nodes %||% 5L)^pinfo$n_eta *
                (if (!is.null(.co)) nrow(.co$X)
                 else (pinfo$cov_nodes %||% 7L)^(.jc[["pc_m"]] %||% .jc$pc) *
                      max(.jc$n_cell %||% 1L, 1L))
        # ONE expression for the cost, used by both the decision and the message:
        # written out separately they had already drifted, the gate pricing
        # m^r * n_cell while the message announced m^r.
        .jc_cost <- .admDesignCost(.jc$m, .jc$r, .jc$n_cell)
        if (.jc_cost >= .alt) .jc <- NULL
      }
      if (!is.null(.jc)) {
        studies[[nm]]$.adm_cov_joint <- .jc
        # NOT MESSAGED: which reduction a study gets is an internal decision the
        # caller can't act on, so announcing one per study is just noise.
      }
    }
    # ATTACHED WHENEVER FOUND, even if the joint also admitted -- but NOT as a runtime fallback. .adghGrid
    # prefers the joint and never reads .adm_cov_collapse for a study that carries one; falling through to a
    # different design with a different row count would step the objective mid-optimisation. Kept for INSPECTION.
    if (!is.null(.co)) studies[[nm]]$.adm_cov_collapse <- .co
  }

  # The full product grid is the fallback, so do not allocate or serialise it
  # when either reduction was admitted.
  for (nm in names(studies)[has])
    if (identical(studies[[nm]]$.adm_cov_path, "rows") &&
        !identical(pinfo$cov_integration %||% "on", "sparse") &&
        !.no_design && is.null(studies[[nm]][[".adm_cov_collapse"]]) &&
        is.null(studies[[nm]][[".adm_cov_joint"]]))
      studies[[nm]]$.adm_cov_grid <-
        .admCovGrid(studies[[nm]]$cov_dist, pinfo$cov_nodes %||% 7L)

  # EVERY covariate the ANALYSIS model reads must be described by a study that
  # opted into covariate handling -- a distribution to integrate over, or a
  # `cov` value if it genuinely does not vary in that study. Otherwise it's
  # silently held at whatever rxSolve defaults it to -- the ecological
  # plug-in wearing a fit's clothes. Also catches a MISTYPED covariate name:
  # `WTT` for a model reading `WT` no longer fails where the typo is written,
  # but `WT` is then undescribed and fails here.
  for (nm in names(studies)[opted]) {
    dcl <- c(.admCovSpecNames(studies[[nm]]$cov_dist),
             names(studies[[nm]][["cov"]] %||% list()))
    miss <- setdiff(covs, dcl)
    if (length(miss))
      bad("study '", nm, "' does not describe covariate(s) ",
          paste(sQuote(miss), collapse = ", "),
          ", which the model reads. Give each one a `cov_dist` entry (the ",
          "distribution its subjects span) or, if it does not vary in that ",
          "study, a fixed `cov` value. Leaving it out solves at whatever ",
          "value rxSolve defaults to, which is the ecological plug-in.")
  }

  studies
}

# General covariate marginalisation (ANY functional form)

# The DEFAULT path, and the fallback for every refusal the shift path makes. (WT/70)^theta, exp(theta*WT),
# allometric-in-log, Emax, if/else, categorical, a covariate on several parameters or on one with no random
# effect -- all of it goes through here, with no structural precondition of any kind.

# The trick is that we never have to KNOW the functional form. A covariate reaches rxode2 only as a column of
# the params frame, so if each simulated subject carries its OWN covariate value, rxode2 evaluates whatever the
# model contains and the aggregate moments come out of the pooled ensemble. That is also why it costs admc
# nothing extra: n_sim subjects still means n_sim rows.

# Quantile function for one covariate spec. Supported:
#   list(mu, sd)              normal
#   list(meanlog, sdlog)      lognormal
#   list(values, probs)       discrete / categorical (probs default to uniform)
#   list(quantile = f(u))     anything else, supplied by the caller
# Canonical form for a user-supplied `cov_dist`.

# What a paper reports is a MEAN and an SD on the natural scale, and a CORRELATION. What the internals consume
# is `meanlog`/`sdlog` (or `mu`/`sd`) and a `joint` sampler. Every caller used to bridge that gap by hand, each
# re-deriving the lognormal moment match and writing its own Gaussian copula closure.

# This is the ONE place the friendly grammar is expanded, and it is idempotent, so it can be applied defensively
# wherever a spec enters. It runs BEFORE routing on the estimator path: `cor` becomes a `joint` sampler, and
# `joint` is what adgh refuses. Expanding later would let adgh integrate a product grid over margins whose
# correlation it had silently dropped.

#   cov_dist = list(WT   = list(mean = 72, sd = 16),
#                   CRCL = list(mean = 90, sd = 25),
#                   cor  = 0.6)

# `dist` selects the margin: "lnorm" (default -- covariates in this setting are positive, and a normal margin
# puts mass at and below zero, where a power covariate model returns NaN) or "normal".

# `cor` is the GAUSSIAN COPULA correlation -- the correlation of the latent normals, not the Pearson correlation
# of the covariates themselves. The two coincide for `dist = "normal"` margins and differ slightly otherwise
# (cor = 0.6 realises 0.592 with the lognormal defaults above). Supply a `joint` sampler to match a specific
# Pearson value instead.
.admCovMomentMatch <- function(m, sd, nm, dist) {
  # sd == 0 IS refused, not just a negative one: a constant covariate has no spread to integrate, every design
  # point coincides, and the failure surfaces much later and much less legibly.
  if (is.null(sd) || !is.finite(sd) || sd <= 0)
    stop("admixr2: covariate ", sQuote(nm), " gives `mean` without a finite ",
         "POSITIVE `sd`.", call. = FALSE)
  if (identical(dist, "normal")) return(list(mu = m, sd = sd))
  if (!is.finite(m) || m <= 0)
    stop("admixr2: covariate ", sQuote(nm), " has mean ", m, ", which a ",
         "lognormal margin cannot represent. Give a positive mean, or ",
         'dist = "normal" if the covariate really is unbounded below.',
         call. = FALSE)
  # match the natural-scale mean and SD without squaring either one
  lr <- log(sd) - log(m)
  s2 <- if (lr > 0) 2 * lr + log1p(exp(-2 * lr)) else log1p(exp(2 * lr))
  list(meanlog = log(m) - s2 / 2, sdlog = sqrt(s2))
}

# A covariate a study declares but THE MODEL NEVER READS contributes nothing: f does not depend on it, so
# integrating over it returns f unchanged, and marginalising it out of a Gaussian copula leaves every
# surviving margin exactly as declared. Dropping it is therefore EXACT, and it's what lets a NESTED pair
# share one `studies` object: a covariate LRT's null model simply omits the term. The kept block's latent
# correlation is just the corresponding submatrix of R -- exact for any correlation.
.admCovDistDrop <- function(cov_dist, drop) {
  cd   <- .admCovDistCanon(cov_dist)
  nms  <- .admCovSpecNames(cd)
  keep <- setdiff(nms, drop)
  R    <- cd[["latentR"]]
  lmu  <- cd[["latentMu"]]
  lsd  <- cd[["latentScale"]]
  out  <- cd
  for (nm in drop) out[[nm]] <- NULL
  # The expanded forms are rebuilt from `cor` below; carrying the old sampler
  # across would leave it returning a column its consumers no longer expect.
  # `.adm_strata_joint` goes with them: it is the conditional SAMPLE the
  # sampler indexes -- 8192 rows or more, including the column being dropped --
  # and left behind it rode along in every stratum for the life of the fit
  # object. .admCheckCovariates() re-attaches a reduced copy when it rebuilds.
  out[c("joint", "jointOwn", "discExact", "latentR", "cor", "rho",
        "Sigma", ".adm_strata_joint", "latentMu", "latentScale")] <- NULL
  if (!length(keep)) return(NULL)
  # The dropped margin is latently independent of the rest (checked above), so
  # conditioning did not shift the survivors: their latent means/scales carry over.
  if (!is.null(lmu)) out[["latentMu"]] <- lmu[match(keep, nms)]
  if (!is.null(lsd)) out[["latentScale"]] <- lsd[match(keep, nms)]
  if (!is.null(R) && length(keep) > 1L &&
      identical(dim(R), c(length(nms), length(nms)))) {
    i  <- match(keep, nms)
    Rk <- R[i, i, drop = FALSE]
    dimnames(Rk) <- list(keep, keep)
    out[["cor"]] <- Rk
  }
  .admCovDistCanon(out)
}

# Refuse a bad margin where it is written. A raw `cov_dist` list is checked by
# .admCheckCovariates() at the fit; without this, covDist() and print() passed it on.
.admCovCheckSpec <- function(sp, nm) {
  bad <- function(...) stop("admixr2: covariate ", sQuote(nm), " ", ..., call. = FALSE)
  if (!is.list(sp)) return(invisible())
  v <- sp[["values"]]
  if (!is.null(v)) {
    p <- sp[["probs"]]
    if (!is.numeric(v) || any(!is.finite(v))) bad("needs finite numeric `values`.")
    if (!is.null(p) && (length(p) != length(v) || !is.numeric(p) ||
                        any(!is.finite(p)) || any(p < 0) || sum(p) <= 0))
      bad("needs one non-negative `probs` entry per level, ", length(v), " in all.")
    return(invisible())
  }
  if (is.function(sp[["quantile"]])) return(invisible())
  loc <- sp[["meanlog"]] %||% sp[["mu"]]
  sc  <- if (is.null(sp[["meanlog"]])) sp[["sd"]] else sp[["sdlog"]]
  if (!is.null(loc) && (length(loc) != 1L || length(sc) != 1L || !is.finite(loc) ||
                        !is.finite(sc) || sc <= 0))
    bad("needs a finite location and a finite POSITIVE spread.")
  invisible()
}

# A named matrix is matched by name or not at all: falling back to position put a
# correlation on whichever pair sat in that slot.
.admCovByName <- function(M, nms, what) {
  if (is.null(rownames(M))) rownames(M) <- colnames(M)
  if (is.null(rownames(M))) return(M)
  if (is.null(colnames(M))) colnames(M) <- rownames(M)
  miss <- setdiff(nms, rownames(M))
  if (length(miss))
    stop("admixr2: `", what, "` has no row for ",
         paste(sQuote(miss), collapse = ", "), "; its names are ",
         paste(sQuote(rownames(M)), collapse = ", "), ".", call. = FALSE)
  M[nms, nms, drop = FALSE]
}

.admCovDistCanon <- function(cov_dist) {
  if (!is.list(cov_dist) || !length(cov_dist)) return(cov_dist)
  nms <- .admCovSpecNames(cov_dist)
  if (!length(nms)) return(cov_dist)

  for (nm in nms) {
    sp <- cov_dist[[nm]]
    if (!is.list(sp) || is.null(sp[["mean"]])) next
    # an explicit canonical form always wins; `mean` is only a shorthand
    if (!is.null(sp$quantile) || !is.null(sp$values) ||
        !is.null(sp$meanlog)  || !is.null(sp$mu)) next
    d <- tolower(sp$dist %||% "normal")
    if (!d %in% c("lnorm", "lognormal", "normal", "norm"))
      stop("admixr2: covariate ", sQuote(nm), ' has dist = "', sp$dist,
           '"; only "lnorm" and "normal" are understood as shorthands. ',
           "Supply a `quantile` function for anything else.", call. = FALSE)
    mm <- .admCovMomentMatch(sp[["mean"]], sp[["sd"]], nm,
                             if (d %in% c("normal", "norm")) "normal" else "lnorm")
    sp[["mean"]] <- NULL; sp[["dist"]] <- NULL
    if (!is.null(mm$meanlog)) sp[["sd"]] <- NULL
    cov_dist[[nm]] <- utils::modifyList(sp, mm)
  }

  # THREE spellings of the same statement, and they must all reach every path. `cor` is the user-facing one;
  # `rho`/`Sigma` are the retired collapse's older normal-scale form, still accepted because published specs
  # are written that way.
  d  <- length(nms)
  cr <- cov_dist[["cor"]]
  cov_dist[["cor"]] <- NULL
  R  <- NULL
  if (!is.null(cr)) {
    if (d < 2L)
      stop("admixr2: `cor` needs at least two covariates; ", d, " declared.",
           call. = FALSE)
    R <- if (length(cr) == 1L) {
      if (d != 2L)
        stop("admixr2: a scalar `cor` is only unambiguous for two covariates; ",
             d, " declared, so give a ", d, " x ", d, " correlation matrix.",
             call. = FALSE)
      matrix(c(1, cr, cr, 1), 2L, 2L)
    } else as.matrix(cr)
    if (!identical(dim(R), c(d, d)))
      stop("admixr2: `cor` is ", nrow(R), " x ", ncol(R), " but ", d,
           " covariates are declared.", call. = FALSE)
    # Order the matrix to the declared covariates when it says which is which; a named matrix in a different
    # order would otherwise correlate the wrong pair. This has to happen HERE, in the branch that can receive
    # a named matrix from the user -- doing it after the branches ran once against a matrix whose dimnames had
    # already been stripped, i.e. never at all.
    R <- .admCovByName(R, nms, "cor")
  } else if (!is.null(cov_dist[["Sigma"]])) {
    S <- as.matrix(cov_dist[["Sigma"]])
    if (!identical(dim(S), c(d, d)))
      stop("admixr2: `Sigma` is ", nrow(S), " x ", ncol(S), " but ", d,
           " covariates are declared.", call. = FALSE)
    S <- .admCovByName(S, nms, "Sigma")
    if (any(diag(S) <= 0))
      stop("admixr2: `Sigma` has a non-positive diagonal entry, so it ",
           "describes no distribution.", call. = FALSE)
    R <- stats::cov2cor(S)
  } else if (!is.null(cov_dist[["rho"]]) &&
             any(abs(as.numeric(cov_dist[["rho"]])) > 1e-12)) {
    rr <- as.numeric(cov_dist[["rho"]])[1L]
    if (d < 2L)
      stop("admixr2: `rho` needs at least two covariates; ", d, " declared.",
           call. = FALSE)
    # scalar rho applies to EVERY pair
    R <- matrix(rr, d, d); diag(R) <- 1
  }
  lmu <- cov_dist[["latentMu"]]
  if (!is.null(lmu) && (!is.numeric(lmu) || length(lmu) != d ||
                        !all(is.finite(lmu))))
    stop("admixr2: `latentMu` must be a finite numeric vector of length ",
         d, " (one latent mean per declared covariate).", call. = FALSE)
  lsd <- cov_dist[["latentScale"]] %||% rep(1, d)
  if (!is.numeric(lsd) || length(lsd) != d || !all(is.finite(lsd)) ||
      any(lsd <= 0))
    stop("admixr2: `latentScale` must be a positive finite numeric vector of ",
         "length ", d, " (one latent scale per declared covariate).",
         call. = FALSE)
  if (is.null(R)) return(cov_dist)
  # An explicit sampler is the more specific statement; do not override it.
  if (is.function(cov_dist[["joint"]])) return(cov_dist)
  if (!is.numeric(R) || !all(is.finite(R)))
    stop("admixr2: `cor` is not a valid finite correlation matrix.",
         call. = FALSE)
  if (!isSymmetric(R, tol = sqrt(.Machine$double.eps)))
    stop("admixr2: `cor` is not symmetric, so it describes no distribution.",
         call. = FALSE)
  if (any(abs(diag(R) - 1) > sqrt(.Machine$double.eps)))
    stop("admixr2: `cor` must have unit diagonal, so it describes no distribution.",
         call. = FALSE)
  dimnames(R) <- NULL                    # ordered above, in the branch that can
  Lc <- tryCatch(chol(R), error = function(e) NULL)   # receive a named matrix
  if (is.null(Lc))
    stop("admixr2: `cor` is not positive definite, so it describes no ",
         "distribution.", call. = FALSE)
  # admixr2 built this copula, so it also knows its DENSITY -- letting covStrata() condition on an exact
  # covariate value by sampling-importance-resampling rather than binning:
  #   c(u) = |R|^-1/2 exp(-0.5 z' (R^-1 - I) z),   z = qnorm(u)
  # NOT named `cor_matrix`: `$` PARTIAL-MATCHES, so `cov_dist$cor` would silently return this everywhere.
  cov_dist[["latentR"]] <- R
  cov_dist[["discExact"]] <- .admCovDiscExact(cov_dist, nms, R)
  margins <- lapply(nms, function(nm) cov_dist[[nm]])
  # Marked as OURS, so covStrata() knows a closure carrying this flag can be safely rebuilt after truncating
  # the margins; a user's own `joint` is never rebuilt.
  cov_dist[["jointOwn"]] <- TRUE
  cov_dist[["joint"]] <- local({
    nms <- nms; margins <- margins; Lc <- Lc; d <- d; lmu <- lmu; lsd <- lsd
    function(u) {
      # ONE tolerance, shared with every other site -- .admCovU(). This closure used to clamp at 1e-12, and
      # .admCovGrid hands it uniforms it has ALREADY clamped at .Machine$double.eps, so the looser bound silently
      # won on the dependent path: the same design point sat at qnorm -7.03 through a correlated spec and -8.13
      # through an independent one.
      cl  <- function(x) pmin(pmax(x, .Machine$double.eps),
                              1 - .Machine$double.eps)
      z   <- stats::qnorm(cl(u)) %*% Lc
      # A CONDITIONED copula carries its latent mean and scale here (see
      # .admCovStrata): z | stratum ~ N(latentMu, diag(latentScale) R
      # diag(latentScale)), sampled as N(0, R) rescaled and shifted.
      if (!is.null(lmu) || any(lsd != 1))
        z <- sweep(sweep(z, 2L, lsd, "*"),
                   2L, lmu %||% numeric(d), "+")
      out <- vapply(seq_len(d), function(j)
        .admCovQuantile(margins[[j]], .admCovU(z[, j])),
        numeric(nrow(u)))
      out <- matrix(out, nrow = nrow(u), ncol = d)
      colnames(out) <- nms
      out
    }
  })
  cov_dist
}

.admCovQuantile <- function(spec, u) {
  # `values` FIRST, matching .admCovNodesFor, .admCovMeanOf, .admCovTruncSpec and .admCovDiscExact -- testing
  # `quantile` first made a spec carrying both integrate as CONTINUOUS under admc while adgh enumerated its levels.
  if (!is.null(spec$values)) {
    pr <- spec$probs %||% rep(1 / length(spec$values), length(spec$values))
    pr <- pr / sum(pr)
    return(as.numeric(spec$values)[findInterval(u, cumsum(pr), rightmost.closed = TRUE) + 1L])
  }
  if (is.function(spec$quantile)) return(as.numeric(spec$quantile(u)))
  if (!is.null(spec$meanlog)) return(stats::qlnorm(u, spec$meanlog, spec$sdlog))
  stats::qnorm(u, spec$mu, spec$sd)
}

# Deterministic per-row covariate values for `n` simulated subjects.

# Deterministic on purpose: the covariate distribution is DATA, not a parameter, so the same rows must come
# back on every objective evaluation or the optimizer sees noise. Common random numbers therefore hold with no
# seed plumbing.

# The uniforms are taken from Sobol dimensions AFTER the eta dimensions. sobol(n, dim = k)[, 1:j] is exactly
# sobol(n, dim = j) (verified), so this yields dimensions genuinely different from the ones .admMakeZ used for eta.
#
# DEPENDENT COVARIATES. `cov_dist$joint` is a function taking the n x d matrix of uniforms admixr2 draws and
# returning the n x d matrix of covariate values -- exactly the shape a copula produces, an R-vine included:
# sample the vine on the uniform scale, then push each column through its own marginal quantile function.
#
# NOT REACHABLE FROM THE PUBLIC API RIGHT NOW: covDist() and admStudy(population =) both refuse a caller's own
# `joint`, pending the vine-copula work. What arrives here is the sampler admixr2 BUILDS from `cor`
# (`jointOwn`) and the conditional sampler a stratum rebuilds. The path below is exercised by both, and by
# tests that set `joint` on the spec directly, so it stays live -- this is a closed door, not deleted code.
#
# The uniforms come from ADMIXR2's Sobol stream, deliberately, and a user sampler must consume them rather than
# draw its own -- common random numbers across iterations is what lets a finite difference of the objective
# mean anything, and a sampler reseeding internally (e.g. calling RVineSim() without `U`) turns it into noise.
#
#   cov_dist = list(
#     WT  = list(quantile = function(u) qlnorm(u, log(70), 0.25)),
#     AGE = list(quantile = function(u) qgamma(u, 9, 0.3)),
#     joint = function(u) {                       # u is n x 2, columns WT, AGE
#       v <- VineCopula::RVineSim(nrow(u), RVM, U = u)   # dependence
#       cbind(WT  = qlnorm(v[, 1], log(70), 0.25),
#             AGE = qgamma(v[, 2], 9, 0.3))
#     })
.admCovRowsFor <- function(cov_dist, n, n_eta) {
  # `rho`/`Sigma` are dependence metadata; `joint` is the sampler itself.
  cov_dist <- .admCovDistCanon(cov_dist)
  nms <- .admCovSpecNames(cov_dist)
  d   <- length(nms)
  u   <- randtoolbox::sobol(n, dim = n_eta + d)
  if (!is.matrix(u)) u <- matrix(u, nrow = n)
  u   <- u[, n_eta + seq_len(d), drop = FALSE]
  # sobol emits an exact 0 in its first row; qnorm(0) is -Inf.
  u   <- pmin(pmax(u, .Machine$double.eps), 1 - .Machine$double.eps)
  colnames(u) <- nms

  jf <- cov_dist[["joint"]]
  if (is.function(jf)) {
    out <- tryCatch(as.matrix(jf(u)), error = function(e)
      stop("cov_dist$joint failed on the ", n, " x ", d, " uniform matrix: ",
           conditionMessage(e), call. = FALSE))
    if (!is.matrix(out) || nrow(out) != n)
      stop("cov_dist$joint must return a matrix with one ROW per subject (",
           n, "); got ", nrow(out), ".", call. = FALSE)
    if (is.null(colnames(out)) || !setequal(colnames(out), nms))
      stop("cov_dist$joint must return columns named ",
           paste(sQuote(nms), collapse = ", "), "; got ",
           if (is.null(colnames(out))) "none" else
             paste(sQuote(colnames(out)), collapse = ", "), ".", call. = FALSE)
    out <- out[, nms, drop = FALSE]
    if (!all(is.finite(out)))
      stop("cov_dist$joint returned non-finite covariate values.", call. = FALSE)
    return(out)
  }

  .admCovXFromU(cov_dist, nms, u)
}

# Shared covariate-design primitives
#
# Five designs -- the product grid, the sparse grid, the strata, the covariate collapse and the joint collapse
# -- do the same four things to a `cov_dist`: enumerate its discrete margins, refuse a discrete margin that is
# latently correlated with a continuous one, factorise the continuous correlation, and push latent normal
# nodes through each margin's quantile function. Each used to spell all four out -- and that copy-paste already
# cost one bug: .admCovSparseGrid had the REFUSAL left out, so a correlated discrete covariate was integrated
# as if it were independent.

# The RANK of a loading matrix, from its singular values.
#
# One tolerance, because rank is the most consequential number either collapse
# computes: it IS the dimension of the integral and therefore the NUMBER of
# design points, which must be frozen at admission -- a rank that moved mid-fit
# would change the point count and step the objective. .admCovCollapse and
# .admJointDesign each carried their own copy, so loosening one would have made
# the two disagree about the dimension of the same latent space.
.ADM_RANK_TOL <- 1e-8

.admSvdRank <- function(sv, tol = .ADM_RANK_TOL)
  sum(sv$d > max(sv$d) * tol)

# Orthonormal basis for the span of a loading matrix, for every collapse.
#
# The three rank POLICIES differ and must: .admCovCollapse() certifies its rank
# against the fitted parameters, .admJointDesign() freezes the one admission
# settled on, .admCovSpan() fixes it at the sum so the shape cannot change. What
# they share is this -- one basis convention, one validity screen. A B that has
# GAINED rank since `r` was fixed is refused, not silently re-ranked.
.admSpanBasis <- function(B, r = NULL, max_r = NULL) {
  sv <- tryCatch(svd(B), error = function(e) NULL)
  if (is.null(sv) || !length(sv$d) || max(sv$d) <= 0) return(NULL)
  if (is.null(r)) r <- .admSvdRank(sv)
  if (!is.finite(r) || r < 1L || .admSvdRank(sv) > r) return(NULL)
  if (!is.null(max_r) && r > max_r) return(NULL)
  list(U = sv$u[, seq_len(r), drop = FALSE], r = r)
}

# The uniform a latent normal node maps to.
#
# ONE tolerance: pnorm() saturates to exactly 0 or 1 in the tails, after which a margin's quantile function
# returns +/-Inf. Previously nine sites clamped at .Machine$double.eps and one at 1e-12.
.admCovU <- function(z)
  pmin(pmax(stats::pnorm(z), .Machine$double.eps), 1 - .Machine$double.eps)

# Latent normal nodes -> covariate values, one column per margin.
#
# Z is n x length(cn) on the LATENT scale (already rotated and scaled by the caller); the result is n x
# length(cn) on each covariate's own scale, named. The matrix() is not decoration: vapply drops to a vector at
# n == 1 or at one covariate.
.admCovXFromZ <- function(cd, cn, Z) {
  Z <- as.matrix(Z)
  # A conditioned copula's latent shift and scale: the design's Z is centred at
  # 0 with unit variance, the covariate map sees Z * latentScale + latentMu --
  # the same transform the joint closure applies.
  pos <- match(cn, .admCovSpecNames(cd))
  lsd <- cd[["latentScale"]]
  lmu <- cd[["latentMu"]]
  if (!is.null(lsd) || !is.null(lmu)) {
    if (!is.null(lsd)) Z <- sweep(Z, 2L, lsd[pos], "*")
    if (!is.null(lmu)) Z <- sweep(Z, 2L, lmu[pos], "+")
  }
  .admCovXFromU(cd, cn, .admCovU(Z))
}

# The same push, from UNIFORMS rather than latent normals -- what a copula's output needs, since
# inverse_rosenblatt() and admixr2's own sampler both hand back the copula scale and neither knows the
# margins.
.admCovXFromU <- function(cd, cn, U) {
  U <- as.matrix(U)
  matrix(vapply(seq_along(cn), function(k)
    .admCovQuantile(cd[[cn[k]]], U[, k]), numeric(nrow(U))),
    nrow(U), length(cn), dimnames = list(NULL, cn))
}

# Exact enumeration of the discrete margins: their levels and probabilities ARE the integration rule, so they
# are crossed whole rather than put on any rule.

# Returns the pieces every caller wanted between them -- the per-margin levels and normalised probabilities, the
# crossed cells with their probabilities, and the cells as named lists for the probe. Reads each margin through
# .admCovNodesFor, where "probs, defaulting to uniform, normalised" already lived.
.admCovDiscCells <- function(cd, dn) {
  if (!length(dn))
    return(list(lv = list(), pr = list(), cells = matrix(numeric(0), 1L, 0L),
                pcell = 1, cell_list = list(list())))
  nodes <- lapply(dn, function(n) .admCovNodesFor(cd[[n]], 1L))
  lv <- lapply(nodes, `[[`, "x")
  pr <- lapply(nodes, `[[`, "w")
  cells <- as.matrix(expand.grid(lv, KEEP.OUT.ATTRS = FALSE))
  colnames(cells) <- dn
  pcell <- apply(as.matrix(expand.grid(pr, KEEP.OUT.ATTRS = FALSE)), 1L, prod)
  list(lv = lv, pr = pr, cells = cells, pcell = as.numeric(pcell),
       cell_list = lapply(seq_len(nrow(cells)), function(i)
         as.list(stats::setNames(cells[i, ], dn))))
}

# The latent structure a design may use, or NULL if it may not.
#
# Refuses any correlated DISCRETE margin: a level is a latent-normal interval, not a point, and
# `.admCovDiscCells()` only has marginal probabilities so it cannot preserve that dependence. Then subsets the
# correlation to the continuous block and factorises it. `R` is indexed POSITIONALLY -- latentR carries no
# dimnames -- so `nms` must be the full declared order.
.admCovLatentBlock <- function(cd, nms, cn, dn, R) {
  pc <- length(cn)
  ic <- match(cn, nms); id <- match(dn, nms)
  if (length(dn) && !is.null(R)) {
    R0 <- R; diag(R0) <- 0
    if (any(abs(R0[id, , drop = FALSE]) > 0)) return(NULL)
  }
  Rc <- if (is.null(R)) diag(1, pc) else R[ic, ic, drop = FALSE]
  Lc <- tryCatch(chol(Rc), error = function(e) NULL)
  if (is.null(Lc)) return(NULL)
  c(list(ic = ic, id = id, Rc = Rc, Lc = Lc), .admCovDiscCells(cd, dn))
}

# Deterministic quadrature nodes + weights for one covariate (adgh path). Discrete specs enumerate exactly;
# normal/lognormal use Gauss-Hermite.
.admCovNodesFor <- function(spec, n_nodes) {
  if (!is.null(spec$values)) {
    pr <- spec$probs %||% rep(1 / length(spec$values), length(spec$values))
    return(list(x = as.numeric(spec$values), w = pr / sum(pr)))
  }
  # A DEGENERATE POINT NEEDS ONE NODE, NOT n_nodes COPIES OF ITSELF: a point spec (a stratified covariate held
  # at pt_spec) carries only `quantile`, and without this branch it was handed the whole standard-normal axis.
  if (isTRUE(spec[[".point"]]))
    return(list(x = as.numeric(spec$quantile(0.5)), w = 1))
  g <- .adghNodes1(n_nodes)                       # standard-normal nodes/weights
  # A user-supplied quantile function: E_a[h(a)] = E_z[h(F^-1(Phi(z)))] for z ~ N(0,1), an exact quadrature for
  # ANY margin. CLAMP before it sees the nodes: pnorm() returns exactly 1 from |z| >= 8.30 (reached at 31
  # nodes), and an unbounded quantile is then infinite (qweibull(1, 1.5, 55) = Inf), propagating silently.
  if (is.function(spec$quantile))
    return(list(x = as.numeric(spec$quantile(
                     .admCovU(g$x))), w = g$w))
  # the closed forms are safe: built from g$x directly, never from a probability
  if (!is.null(spec$meanlog)) list(x = exp(spec$meanlog + spec$sdlog * g$x), w = g$w)
  else                        list(x = spec$mu + spec$sd * g$x,              w = g$w)
}

# Metadata siblings of the per-covariate specs. Named once, because every consumer that enumerated
# `names(cov_dist)` and forgot them produced a different wrong answer: .admCovGrid tried to read `$values` off a
# numeric `rho` and off the `joint` CLOSURE, and .admCheckCovariates reported "declares cov_dist for 'rho',
# which the model never reads".
.ADM_COV_META <- c("rho", "Sigma", "cor", "joint", "jointOwn", "latentR",
                   "discExact",
                   # the conditional sample a stratum's sampler is built from,
                   # kept so .admCovDistDrop() can rebuild it -- see
                   # .admStrataJoint(). Not a covariate, so it must never be
                   # read as one.
                   ".adm_strata_joint",
                   # latent mean shift of a CONDITIONED copula (one entry per
                   # declared covariate, positional): z ~ N(latentMu, R) is
                   # sampled as qnorm(u) %*% chol(R) + latentMu. Set by
                   # .admCovStrata() when it conditions on a correlated stratum.
                   "latentMu",
                   # ... and its latent SCALE: the conditional latent covariance
                   # Sc has diagonal != 1, so z ~ N(mu, Sc) is sampled as
                   # (qnorm(u) %*% chol(cov2cor(Sc))) * latentScale + latentMu.
                   "latentScale")

# Discrete margins a `joint` sampler maps STRAIGHT FROM THEIR OWN UNIFORM.
#
# A discrete margin normally cannot ride a quadrature grid once the covariates are dependent: the sampler mixes
# the uniforms before mapping them to levels, so fixing the INPUT uniform does not fix the OUTPUT level (a
# covariate declared 0.55/0.45 came off the grid at 0.477). But whenever column j is latently independent of
# the rest, chol(R)[, j] is e_j, so `z[, j] = qnorm(u[, j])` and the level is a monotone function of that
# margin's own uniform after all -- common: sex, genotype or formulation alongside a correlated (WT, CRCL) pair.
# Recorded by whoever BUILDS the sampler; a user `joint` is opaque and never gets the flag.
.admCovDiscExact <- function(cov_dist, nms, R, tol = 1e-12) {
  keep <- vapply(seq_along(nms), function(j) {
    if (is.null(cov_dist[[nms[j]]][["values"]])) return(FALSE)
    all(abs(R[j, -j, drop = TRUE]) < tol)
  }, logical(1))
  nms[keep]
}

.admCovSpecNames <- function(cov_dist) setdiff(names(cov_dist), .ADM_COV_META)

# Covariate STRATA -- the per-covariate stratify/marginalise split
#
# A published source conditions its model on SOME covariates and not others, and the matching rule is per
# covariate, not per study:
#
#   STRATIFY   on the covariates the source's own model fitted
#   MARGINALISE over the ones it did not, using the source's covariate
#              distribution -- on BOTH the observed and the predicted side
#
# A full product grid over ALL covariates for EVERY source is the failure this exists to prevent: a model with
# no term in x is evaluated at nodes that vary x, answers "no change" at every one, and that FABRICATED null
# contrast is scored as evidence against sources that have a real one (measured: -53.2% against a true 0.450).
#
# GENERATION-SIDE, NOT AN ESTIMATOR SETTING, because stratifying needs per-stratum OBSERVATIONS. So strata
# arrive as ordinary studies, each with its own n and data.
#
# CONDITIONING. Within stratum k the covariates the source did NOT fit are marginalised over their distribution
# CONDITIONAL on that stratum -- the unconditional shortcut predicts the average-x2 response at every x1 node
# while high-x1 subjects had high x2, biasing the stratified covariate's own coefficient (relative error of the
# block mean: 1e-3 conditional against 0.20 at rho = 0.3 and 0.96 at rho = 0.85). Done in U-SPACE, which is
# what makes it work for an arbitrary sampler: a copula maps INDEPENDENT uniforms to dependent values, so
# holding the leading uniforms fixed and varying the rest samples the conditional distribution. This route is
# gone for an opaque sampler though: fixing the stratified covariates' INPUT uniforms requires leading the
# sampler's own conditioning cascade, so a user `joint` bins the sampler's OUTPUT instead.
#
# A CONVERGENCE PARAMETER, NOT A MODELLING CHOICE -- the old default of 5 read like a preference. The
# well-defined object is the J -> infinity limit (N * E_a[l]); any finite J approximates it, and under
# misspecification the answer can jump between basins rather than drift (a verified counterexample flips from
# beta = 1.57 at J = 4 to 1.6e-05 at J = 5). Drive it up until the answer stops moving.
#
# How J-dependent the objective is depends on the rule: measured across J = 5 to 100 on one conditional source,
# Gauss-Hermite moves 0.03 units, pooled bins (an opaque `joint` only) move 51 and are still moving. So OFV,
# AIC, BIC and a likelihood ratio ARE comparable across resolutions on the default path, not the pooled one.
# The value is stamped onto every generated study and carried onto the fit so anova() can refuse the comparison.
.ADM_STRATA_NODES <- 9L

# The node resolution a source ASKED for. `.adm_strata_nodes` is stamped on the
# expanded studies after the design is cut, so reading it at admission silently
# returned the default and certified a rule the construction never used.
.admStrataNodes <- function(s) s[["strata_nodes"]] %||% .ADM_STRATA_NODES

# CDF of one canonical covariate margin. +/-Inf map to 0/1 exactly: the grid
# behind a `quantile` margin starts at 1e-6, and `rule = 2` returned that for
# -Inf, so an open first dose band read as cutting off mass below -Inf.
.admCovCdfOf <- function(spec) {
  # an enrolled margin knows its distribution function exactly
  f <- if (is.function(spec[[".cdf"]])) spec[[".cdf"]]
  else if (!is.null(spec[["meanlog"]]))
    function(x) stats::plnorm(x, spec[["meanlog"]], spec[["sdlog"]])
  else if (!is.null(spec[["mu"]]))
    function(x) stats::pnorm(x, spec[["mu"]], spec[["sd"]])
  else if (is.function(spec[["quantile"]])) local({
    gu <- seq(1e-6, 1 - 1e-6, length.out = 20001L)
    gx <- as.numeric(spec[["quantile"]](gu))
    function(x) stats::approx(gx, gu, xout = x, rule = 2L, ties = "ordered")$y
  })
  else stop("admixr2: this covariate margin has no CDF admixr2 can evaluate; ",
            "declare it as normal, lognormal, or with a `quantile` function.",
            call. = FALSE)
  function(x) {
    x <- as.numeric(x); out <- f(x)
    out[x == -Inf] <- 0; out[x == Inf] <- 1
    out
  }
}

# Truncate one covariate's margin to the range a source actually enrolled.
#
# Strata are cut from the analyst's `cov_dist` over its FULL support, so a published model gets evaluated --
# and credited as evidence -- at covariate values where that study enrolled nobody. The inflation is exact
# (information_claimed / information_earned = var_assumed / var_enrolled, measured at 3.43x for a source that
# enrolled +/- 1 SD): not bias, but FALSE CONFIDENCE. Truncating the SPEC rather than either branch of
# .admCovStrata means both the exact-conditioning route and the pooled route inherit it via .admCovQuantile.
#
# An endpoint may be -Inf/Inf: a dose band is the same truncation with an open end, and goes through here.
.admCovTruncSpec <- function(spec, rng, nm) {
  bad <- function(...) stop("admixr2: ", ..., call. = FALSE)
  if (is.null(rng)) return(spec)
  rng <- sort(as.numeric(rng))
  if (length(rng) != 2L || anyNA(rng) || rng[1L] >= rng[2L])
    bad("`cov_range` for ", sQuote(nm), " must be two increasing ",
        "values, e.g. c(52, 118).")
  # DISCRETE: a range keeps the levels inside it and renormalises
  if (!is.null(spec[["values"]])) {
    v  <- as.numeric(spec[["values"]])
    pr <- spec[["probs"]] %||% rep(1 / length(v), length(v))
    k  <- v >= rng[1L] & v <= rng[2L]
    if (!any(k)) bad("`cov_range` for ", sQuote(nm), " excludes every level.")
    return(list(values = v[k], probs = pr[k] / sum(pr[k])))
  }
  # CONTINUOUS: re-map u onto [F(a), F(b)], which is the truncated quantile function. Weights renormalise
  # automatically over the truncated support, so sum(n_k) = n still holds.
  cdf <- tryCatch(.admCovCdfOf(spec), error = function(e)
    bad("`cov_range` was given for ", sQuote(nm), " but its margin is not ",
        "one admixr2 can invert (declare it as normal, lognormal, or with ",
        "a `quantile` function)."))
  pa <- cdf(rng[1L]); pb <- cdf(rng[2L])
  if (!is.finite(pa) || !is.finite(pb) || pb - pa < 1e-8)
    bad("`cov_range` for ", sQuote(nm), " covers essentially none of its ",
        "declared distribution -- check the range and the margin agree on ",
        "units.")
  # `.band` is [F(a), F(b)] on the FULL margin, so .admCovStrata() can map a
  # node back to the latent the copula couples through, qnorm(pa + u (pb - pa)).
  # A spec truncated twice composes onto the full margin it was cut from.
  b0 <- spec[[".band"]] %||% c(0, 1)
  list(quantile = function(u) .admCovQuantile(spec, pa + u * (pb - pa)),
       .band = b0[1L] + c(pa, pb) * (b0[2L] - b0[1L]))
}

# Truncate a WHOLE `cov_dist` to the ranges a source enrolled.
#
# Shared by the two routes a `range` can take, because the truncation is the
# same fact either way: strata cut from a conditional covariate are cut from the
# truncated margin, and a marginal covariate is integrated over the truncated
# margin. Only .admCovStrata() used to do this, so a source conditional on nothing
# carried its `cov_range` to the end and was scored against its full declared
# support -- the `mean +/- SD` transcribed from a baseline table, which is the
# case `range` exists for.
.admCovApplyRange <- function(cov_dist, cov_range) {
  if (is.null(cov_range) || !length(cov_range)) return(cov_dist)
  bad <- function(...) stop("admixr2: ", ..., call. = FALSE)
  cov_dist <- .admCovDistCanon(cov_dist)
  nms <- .admCovSpecNames(cov_dist)
  if (!is.list(cov_range) || is.null(names(cov_range)))
    bad("`cov_range` must be a NAMED list, e.g. list(WT = c(52, 118)).")
  if (!all(names(cov_range) %in% nms))
    bad("`cov_range` names covariate(s) ",
        paste(sQuote(setdiff(names(cov_range), nms)), collapse = ", "),
        " that this study's `cov_dist` does not declare.")
  # REFUSE RATHER THAN NO-OP. Truncation rewrites the margin specs and
  # everything downstream draws through `joint` instead. One admixr2 BUILT is
  # rebuilt from the truncated margins below; an opaque one cannot be, so the
  # range was accepted, documented as truncating, and reached nothing.
  if (is.function(cov_dist[["joint"]]) && !isTRUE(cov_dist[["jointOwn"]]))
    bad("an enrolled `range` cannot be applied to a `cov_dist` that supplies ",
        "its own `joint` sampler, because admixr2 truncates the declared ",
        "margins and `joint` is drawn from instead of them. The margins are ",
        "inside your sampler, so truncate them there: for ",
        sQuote(names(cov_range)[1L]),
        ", map its uniform onto [F(lo), F(hi)] before the quantile call, e.g. ",
        "`qlnorm(pa + v * (pb - pa), meanlog, sdlog)`. Or declare the margins ",
        "and `cor` and let admixr2 build the sampler, which can then be ",
        "rebuilt over the truncated ones.")
  for (nm in names(cov_range))
    cov_dist[[nm]] <- .admCovTruncSpec(cov_dist[[nm]], cov_range[[nm]], nm)
  # Discard the derived fields FIRST: the canon short-circuits on an existing `joint`, so re-running it over
  # truncated margins was a no-op and the sampler kept the full declared support. The correlation has to be
  # handed BACK as `cor`, or dropping the derived fields would drop the dependence with them.
  if (isTRUE(cov_dist[["jointOwn"]])) {
    .R   <- cov_dist[["latentR"]]
    .lmu <- cov_dist[["latentMu"]]
    .lsd <- cov_dist[["latentScale"]]
    cov_dist[c("joint", "jointOwn", "latentR", "discExact", "latentMu",
               "latentScale")] <- NULL
    if (!is.null(.R) && length(nms) > 1L &&
        identical(dim(.R), c(length(nms), length(nms)))) {
      dimnames(.R) <- list(nms, nms)
      cov_dist[["cor"]] <- .R
    }
    # Truncating a margin moves no latent mean or scale: the shift lives on the
    # latent scale, the range maps the margin's own uniform, so both carry across.
    if (!is.null(.lmu)) cov_dist[["latentMu"]] <- .lmu
    if (!is.null(.lsd)) cov_dist[["latentScale"]] <- .lsd
  }
  .admCovDistCanon(cov_dist)
}

# Drop one margin and rebuild positional correlation and joint-sampler state.
.admCovDropMargin <- function(cd, drop) {
  # Canonicalise FIRST. The `cor`/`rho`/`Sigma` spellings are dropped below and
  # only `latentR` is carried across, so a spec that had never been through the
  # canon lost its dependence here without a word.
  cd <- .admCovDistCanon(cd)
  if (is.function(cd[["joint"]]) && !isTRUE(cd[["jointOwn"]]))
    stop("admixr2: `by` cannot drop a margin from a user-supplied `joint` ",
         "sampler without changing the dependence among the margins that ",
         "remain. Declare their marginal distribution explicitly instead.",
         call. = FALSE)
  nms  <- .admCovSpecNames(cd)
  keep <- setdiff(nms, drop)
  R    <- cd[["latentR"]]
  if (!is.null(R) && is.character(drop) && !is.na(match(drop, nms))) {
    ridx <- match(drop, nms)
    kidx <- match(keep, nms)
    if (length(kidx) &&
        any(abs(R[ridx, kidx]) > 1e-12, na.rm = TRUE))
      stop("admixr2: cannot materialise correlated ", sQuote(drop),
           " subgroups from the same population distribution; use `stratify = TRUE` ",
           "or declare each subgroup's remaining population distribution explicitly.",
           call. = FALSE)
  }
  out  <- cd
  out[[drop]] <- NULL
  lmu  <- cd[["latentMu"]]
  lsd  <- cd[["latentScale"]]
  out[c("joint", "jointOwn", "discExact", "latentR", "cor", "rho",
        "Sigma", ".adm_strata_joint", "latentMu", "latentScale")] <- NULL
  if (!is.null(lmu) && length(keep)) out[["latentMu"]] <- lmu[match(keep, nms)]
  if (!is.null(lsd) && length(keep)) out[["latentScale"]] <- lsd[match(keep, nms)]
  if (!is.null(R) && length(keep) > 1L &&
      identical(dim(R), c(length(nms), length(nms)))) {
    i  <- match(keep, nms)
    Rk <- R[i, i, drop = FALSE]
    dimnames(Rk) <- list(keep, keep)
    out[["cor"]] <- Rk
  }
  if (!length(.admCovSpecNames(out))) return(NULL)
  .admCovDistCanon(out)
}

# STRATA UNDER RANGES THAT A CORRELATION CARRIES -- or NULL when the joint
# route below is exact and nothing needs doing.
#
# The joint route lays a grid over the stratified covariates rotated by
# chol(R_SS), and a range-truncated margin enters it through its OWN uniform:
# the correlation then acts on the margin's position inside its range, not on
# the full-margin latent the copula couples through, so a correlated partner
# never feels the range (E[WT] 75.00 against 67.63 for CRCL enrolled at 15-40,
# rho = 0.6). A range on a correlated covariate that is NOT stratified never
# reached the stratified nodes at all (67.63 against 70.57 with AGE enrolled
# at 70-90, rho(CRCL, AGE) = -0.6). The target is the copula's normal
# truncated to the box the ranges make; it factorises exactly as
#   p(z | box) = prod_k  P(z_k in r_k | z_<k) * p_trunc(z_k | z_<k)  / P(box),
# so:
#   * every ranged continuous covariate CONNECTED to the stratified set through
#     the correlation takes part -- stratified or not;
#   * the stratified ones are cut in sequence, each from its conditional law
#     truncated to its range; the one a stage weights by P(in range | node) is
#     the one the next stage cuts, so the result does not depend on the order
#     `range` was written in (it used to: 60.46 against 57.54);
#   * the ranged ones that are NOT stratified weight each finished node by
#     P(all of them in range | node), computed the same way, and stay in its
#     cov_dist on their conditional law, truncated to their range.
# A product of exact conditional rules is a rule for the joint law. Untouched,
# bit for bit: a range that no correlation carries to another covariate.
.admCovStrataSeq <- function(cd, S, n_nodes, n_pool, cov_range) {
  cd <- .admCovDistCanon(cd)
  rs <- .admCovSeqSets(cd, S, cov_range)
  if (is.null(rs)) return(NULL)
  res <- .admCovSeqCore(cd, S, n_nodes, n_pool, cov_range, rs$RM)
  out <- res$nodes
  # weights carry P(range | conditioning) factors; normalise once, at the end
  if (res$reweighted) {
    tot <- sum(vapply(out, function(z) z$weight, numeric(1)))
    if (!(tot > 0))
      stop("admixr2: the enrolled ranges of ",
           paste(sQuote(intersect(names(cov_range), .admCovSpecNames(cd))),
                 collapse = ", "),
           " leave no patients under the declared correlation.", call. = FALSE)
    for (k in seq_along(out)) out[[k]]$weight <- out[[k]]$weight / tot
  }
  out
}

# Which ranges a correlation carries. `RM`: ranged continuous covariates, NOT
# stratified, connected to a stratified one through the latent correlation.
# NULL when the joint route is exact: no ranged stratified covariate is coupled
# to another stratified or RM covariate, and RM is empty.
.admCovSeqSets <- function(cd, S, cov_range) {
  nms <- .admCovSpecNames(cd); R <- cd[["latentR"]]
  if (is.null(R) || !length(cov_range) || is.null(names(cov_range))) return(NULL)
  isc  <- function(v) is.null(cd[[v]][["values"]])
  rng  <- Filter(isc, intersect(names(cov_range), nms))
  Sc   <- Filter(isc, intersect(S, nms))
  if (!length(rng) || !length(Sc)) return(NULL)
  adj  <- abs(R) > 1e-12; diag(adj) <- FALSE
  comp <- match(Sc, nms)                       # connected to the stratified set
  repeat {
    nb <- setdiff(which(colSums(adj[comp, , drop = FALSE]) > 0), comp)
    if (!length(nb)) break
    comp <- c(comp, nb)
  }
  RM <- setdiff(intersect(rng, nms[comp]), S)
  RS <- intersect(rng, Sc)
  cpl <- function(v) {
    o <- match(setdiff(c(Sc, RM), v), nms)
    length(o) > 0L && any(adj[match(v, nms), o])
  }
  if (!length(RM) && !any(vapply(RS, cpl, logical(1)))) return(NULL)
  list(RM = RM)
}

# One stage: cut `first` (a ranged stratified covariate) alone; weight each node
# by P(the NEXT ranged stratified covariate in range | node) and re-express that
# one by its conditional margin, then recurse with it FORCED as the next stage's
# `first`. When no ranged stratified covariate is left, the rest are cut
# jointly and every node is weighted by P(RM in range | node). Weights are left
# UNNORMALISED, so the product of the stages' probabilities survives.
.admCovSeqCore <- function(cd, S, n_nodes, n_pool, cov_range, RM = character(0),
                           first = NULL) {
  cd  <- .admCovDistCanon(cd)
  nms <- .admCovSpecNames(cd)
  rS  <- if (length(cov_range)) cov_range[intersect(names(cov_range), nms)]
  isc <- function(v) is.null(cd[[v]][["values"]])
  # a FORCED `first` arrives already on its truncated conditional law (from
  # .admCovRangeStandardise), so its range must not be applied a second time
  forced <- !is.null(first)
  if (is.null(first)) first <- Filter(isc, intersect(names(rS), S))[1L]
  if (is.na(first %||% NA)) {
    # nothing left to cut in sequence: the rest jointly, under every range but
    # the RM ones, which weight the node instead
    st <- .admCovStrata(cd, S, n_nodes, n_pool, warn_range = FALSE,
                        cov_range = .admRangesBut(rS, RM))
    if (!length(RM)) return(list(nodes = st, reweighted = FALSE))
    for (k in seq_along(st)) {
      bx <- .admCovBoxProb(st[[k]]$cov_dist, RM, rS[RM], n_nodes, n_pool)
      st[[k]]$weight   <- st[[k]]$weight * bx$p
      st[[k]]$cov_dist <- bx$cov_dist
    }
    return(list(nodes = Filter(function(z) z$weight > 0, st), reweighted = TRUE))
  }
  rest <- setdiff(S, first)
  nxt  <- Filter(isc, intersect(names(rS), rest))[1L]       # NA when none
  # stage 1: `first` inside its range, and inside every range not on the rest
  # nor on RM (those are conditioned on below)
  cr1 <- .admRangesBut(rS, c(intersect(names(rS), rest), RM, if (forced) first))
  st1 <- .admCovStrata(cd, first, n_nodes, n_pool, warn_range = FALSE,
                       cov_range = cr1)
  out <- list(); rew <- !is.na(nxt) || length(RM) > 0L
  for (nd in st1) {
    cdn <- nd$cov_dist; p <- 1
    if (!is.na(nxt)) {
      sw  <- .admCovRangeStandardise(cdn, nxt, rS[[nxt]])
      p   <- sw$p; cdn <- sw$cov_dist
    }
    # a node whose conditional law puts no mass in the range carries no
    # weight, and truncating that law to the range would describe nothing
    if (!(p > .ADM_SEQ_TINY)) next
    sub <- if (length(rest))
      .admCovSeqCore(cdn, rest, n_nodes, n_pool, .admRangesBut(rS, first), RM,
                     first = if (!is.na(nxt)) nxt)
    else {
      # `first` was the last stratified covariate: only RM is left to weigh
      if (length(RM)) {
        bx <- .admCovBoxProb(cdn, RM, rS[RM], n_nodes, n_pool)
        list(nodes = list(list(cov = list(), cov_dist = bx$cov_dist,
                               weight = bx$p)), reweighted = TRUE)
      } else list(nodes = list(list(cov = list(), cov_dist = cdn, weight = 1)),
                  reweighted = FALSE)
    }
    rew <- rew || sub$reweighted
    for (nd2 in sub$nodes)
      if (nd2$weight > 0)
        out[[length(out) + 1L]] <- list(cov = c(nd$cov, nd2$cov)[S],
                                        cov_dist = nd2$cov_dist,
                                        weight = nd$weight * p * nd2$weight,
                                        n_pool_cell = NA_integer_)
  }
  list(nodes = out, reweighted = rew)
}

# Below this a range probability counts as zero: the node is dropped instead
# of truncating a conditional law that has no mass in the range.
.ADM_SEQ_TINY <- 1e-10

# `rs` without the names in `drop`, NULL when nothing is left.
.admRangesBut <- function(rs, drop) {
  r <- rs[setdiff(names(rs), drop)]
  if (length(r)) r
}

# P(`v` in `rng` | the conditioning `cd` carries), and `cd` with `v` replaced by
# its conditional law TRUNCATED to `rng`, on a standardised latent w:
#   x = Q(Phi(m + s * qnorm(pa + u (pb - pa)))),  [pa, pb] = P-band of w,
# with `.band = c(pa, pb)` so the strata code maps a node back to w. Built in
# closed form from the latent shift and scale: handing the conditional margin
# to the generic range code inverted its CDF on a grid that stops at 1e-6, and
# far in a tail declared a range with real mass to be empty. p = 0 (and `cd`
# unchanged) when the range holds no mass at this conditioning.
.admCovRangeStandardise <- function(cd, v, rng) {
  jb <- match(v, .admCovSpecNames(cd))
  m  <- as.numeric(cd[["latentMu"]][jb] %||% 0)
  s  <- as.numeric(cd[["latentScale"]][jb] %||% 1)
  sp <- cd[[v]]
  zz <- stats::qnorm(.admCovCdfOf(sp)(sort(as.numeric(rng))))
  pa <- stats::pnorm((zz[1L] - m) / s); pb <- stats::pnorm((zz[2L] - m) / s)
  if (!(pb - pa > .ADM_SEQ_TINY)) return(list(p = 0, cov_dist = cd))
  cd[[v]] <- local({
    sp <- sp; m <- m; s <- s; pa <- pa; pb <- pb
    list(quantile = function(u)
      .admCovQuantile(sp, stats::pnorm(m + s * stats::qnorm(pa + u * (pb - pa)))),
      .band = c(pa, pb))
  })
  if (!is.null(cd[["latentMu"]]))    cd[["latentMu"]][jb] <- 0
  if (!is.null(cd[["latentScale"]])) cd[["latentScale"]][jb] <- 1
  list(p = pb - pa, cov_dist = .admCovRecanon(cd))
}

# Re-canonicalise a cov_dist whose margins were edited after canonicalisation:
# the canon short-circuits on an existing `joint`, so the sampler would keep the
# OLD margins. Drop the derived fields, hand the dependence back as `cor`, and
# keep any latent shift and scale -- exactly what .admCovApplyRange() does.
.admCovRecanon <- function(cd) {
  if (!isTRUE(cd[["jointOwn"]])) return(.admCovDistCanon(cd))
  nms <- .admCovSpecNames(cd)
  R   <- cd[["latentR"]]; lmu <- cd[["latentMu"]]; lsd <- cd[["latentScale"]]
  cd[c("joint", "jointOwn", "latentR", "discExact", "latentMu", "latentScale")] <- NULL
  if (!is.null(R) && length(nms) > 1L && identical(dim(R), c(length(nms), length(nms)))) {
    dimnames(R) <- list(nms, nms)
    cd[["cor"]] <- R
  }
  if (!is.null(lmu)) cd[["latentMu"]] <- lmu
  if (!is.null(lsd)) cd[["latentScale"]] <- lsd
  .admCovDistCanon(cd)
}

# P(every covariate in `vars` inside its range | the conditioning `cd`
# carries), and `cd` with each of them on its conditional margin, truncated to
# its range. One: a normal probability. Several: P(first) times the total of a
# sequential cut over them, whose unnormalised weights sum to P(rest | first).
.admCovBoxProb <- function(cd, vars, rng, n_nodes, n_pool) {
  cd <- .admCovDistCanon(cd)
  sw <- .admCovRangeStandardise(cd, vars[1L], rng[[vars[1L]]])
  p  <- sw$p; cdv <- sw$cov_dist
  # no mass in the box: weight 0, and the node is dropped by the caller
  if (!(p > .ADM_SEQ_TINY)) return(list(p = 0, cov_dist = cd))
  if (length(vars) > 1L) {
    sub <- .admCovSeqCore(cdv, vars, n_nodes, n_pool, rng, first = vars[1L])
    p <- p * sum(vapply(sub$nodes, function(z) z$weight, numeric(1)))
    if (!(p > .ADM_SEQ_TINY)) return(list(p = 0, cov_dist = cd))
  }
  # each carried on its conditional law truncated to its range (the copula
  # among their residuals is kept, as for any marginalised covariate)
  for (v in vars[-1L]) {
    sw <- .admCovRangeStandardise(cdv, v, rng[[v]])
    if (!(sw$p > 0)) return(list(p = 0, cov_dist = cd))
    cdv <- sw$cov_dist
  }
  list(p = p, cov_dist = cdv)
}

.admCovStrata <- function(cov_dist, stratify, n_nodes = 5L,
                          n_pool = 32768L, cov_range = NULL,
                          warn_range = TRUE, proj = NULL) {
  cov_dist <- .admCovDistCanon(cov_dist)
  nms <- .admCovSpecNames(cov_dist)
  bad <- function(...) stop("admixr2: ", ..., call. = FALSE)
  if (!length(stratify)) return(NULL)
  if (!is.character(stratify))
    bad("`stratify` must be a character vector of covariate names.")
  if (!all(stratify %in% nms))
    bad("`stratify` names covariate(s) ",
        paste(sQuote(setdiff(stratify, nms)), collapse = ", "),
        " that this study's `cov_dist` does not declare. Declared: ",
        paste(sQuote(nms), collapse = ", "), ".")
  checkmate::assertCount(n_nodes, positive = TRUE)
  # A ranged stratified covariate correlated with another stratified one:
  # the joint grid (and the projected design) would map the range through the
  # margin's own uniform. Condition sequentially instead -- see
  # .admCovStrataSeq(). The no-range warning below still applies to it.
  # (one stratified covariate is enough: a ranged, correlated covariate that is
  # NOT stratified reweights its nodes)
  .seq_needed <- !is.null(cov_range) && length(stratify) >= 1L
  # ...unless the projected design takes this set: its truncated cloud is drawn
  # from the box-truncated law itself (.admCovCloud), exact and much cheaper
  if (.seq_needed && !is.null(proj)) {
    .sc <- Filter(function(v) is.null(cov_dist[[v]][["values"]]), stratify)
    if (length(.sc) == proj$pc && setequal(.sc, proj$cn)) .seq_needed <- FALSE
  }
  if (.seq_needed) {
    .no_rng <- setdiff(stratify, c(names(cov_range), .admCovEnrolled(cov_dist)))
    .seq <- .admCovStrataSeq(cov_dist, stratify, n_nodes, n_pool, cov_range)
    if (!is.null(.seq)) {
      if (warn_range && length(.no_rng))
        warning("admixr2: conditioning on ", paste(sQuote(.no_rng), collapse = ", "),
                " over the FULL declared distribution, because no range was ",
                "given for ", if (length(.no_rng) == 1L) "it" else "them",
                ". Bound it with `cov_range = list(", .no_rng[1L],
                " = c(min, max))`, which truncates the margin as it stands, as ",
                "`subgroup` does in admStudy(); `range` there keeps a reported ",
                "mean and SD instead.",
                call. = FALSE)
      return(.seq)
    }
  }
  # CONDITION ONLY WHERE THE SOURCE ENROLLED. Without a reported range the strata are cut over the whole declared
  # distribution, and the source is credited with evidence at covariate values it never sampled -- see
  # .admCovTruncSpec(). Warn rather than do it silently, because the silent case is the leaky one.
  cov_dist <- .admCovApplyRange(cov_dist, cov_range)
  # ONE WARNING PER FIT, raised by the caller. Conditioning is derived now, so
  # every published-model source whose model estimated a coefficient reaches
  # here -- a per-call warning made the default path noisy for a user who asked
  # for nothing, and it named `cov_range`, an internal spec field, where the
  # argument they can actually pass is `range`. .admExpandStrata() collects the
  # covariates with no range and says it once; covStrata(), called directly,
  # still warns for itself.
  .no_rng <- setdiff(stratify, c(names(cov_range), .admCovEnrolled(cov_dist)))
  if (warn_range && length(.no_rng))
    warning("admixr2: conditioning on ", paste(sQuote(.no_rng), collapse = ", "),
            " over the FULL declared distribution, because no range was given ",
            "for ", if (length(.no_rng) == 1L) "it" else "them",
            ". The source is then credited with evidence at covariate values ",
            "it may never have enrolled -- the overstatement is ",
            "var(declared)/var(enrolled), which is 3.4x for a source spanning ",
            "+/-1 SD. Bound it with `cov_range = list(",
            .no_rng[1L], " = c(min, max))`, which truncates the margin as it stands, ",
            "as `subgroup` does in admStudy(); `range` there keeps a reported ",
            "mean and SD instead.",
            call. = FALSE)

  d  <- length(nms)
  iS <- match(stratify, nms)

  # === EXACT point conditioning, for a copula admixr2 BUILT ==================
  # Fixing the stratified covariates' uniforms and varying the rest only conditions correctly when they lead
  # the sampler's own cascade; for an OPAQUE sampler the pool route below handles it instead.
  #
  # When the dependence came from `cor`/`rho`/`Sigma`, admixr2 built the copula and the conditional is closed
  # form on the latent scale: z_-S | z_S ~ N(A z_S, Sig_-S - A Sig_S,-S), A = Sig_-S,S Sig_SS^-1. So the fast
  # rule is the default wherever the latent structure is KNOWN -- an explicit `cor` or no declared dependence
  # at all (`latentR` recorded only when `cor` was supplied). An opaque user `joint` is the one case that stays
  # pooled, since nothing can be conditioned there.

  Rm <- cov_dist[["latentR"]]
  if (is.null(Rm) && is.null(cov_dist[["joint"]])) Rm <- diag(length(nms))
  disc <- vapply(nms, function(n) !is.null(cov_dist[[n]][["values"]]),
                 logical(1))
  # A DISCRETE COVARIATE RIDES THIS BRANCH ONLY IF IT IS LATENTLY INDEPENDENT
  # of the rest: chol(R)[, j] is then e_j, its level a monotone function of
  # its own uniform, so it enumerates EXACTLY. Correlated with a continuous
  # covariate it's a TRUNCATION of the latent, not a point, and keeps the
  # pooled route -- discreteness used to send the whole study (most real
  # covariate models: sex, genotype, formulation) to the pooled route, which
  # represents a node by an equal-weight SAMPLE and can manufacture curvature
  # in a coefficient that isn't identified at all.
  disc_sep <- !any(disc) || (!is.null(Rm) && all(vapply(which(disc), function(j)
    all(abs(Rm[j, -j, drop = TRUE]) < 1e-12), logical(1))))
  if (!is.null(Rm) && disc_sep) {
    iSc <- iS[!disc[iS]]; iSd <- iS[disc[iS]]
    iM  <- setdiff(seq_len(d), iS)
    iMc <- iM[!disc[iM]]
    # --- the stratified block ------------------------------------------------
    # Gauss-Hermite over the continuous stratified covariates, CROSSED with the levels of the discrete ones.
    # Weights multiply: the discrete block is latently independent, so the cell probability factorises exactly.
    #
    # ROTATED BY chol(R_SS), or the nodes are laid out as if the conditional covariates were INDEPENDENT
    # (measured on WT/AGE at rho = 0.9: weight-weighted correlation across the 25 strata was 0.0000). chol(R)
    # is upper triangular with U'U = R, so Z %*% U has covariance R and every COLUMN is still standard normal.
    # A PROJECTED design replaces the product grid where one was admitted: the
    # nodes then sit on span(source, analysis) at J^r rather than on the
    # covariates at J^p. Only when the stratified set IS the whole continuous
    # set, which is what the derivation gives; a hand-picked subset keeps the
    # product rule rather than silently gridding a different space.
    if (!is.null(proj) && length(iSc) == proj$pc &&
        setequal(nms[iSc], proj$cn) && !isTRUE(proj$trunc)) {
      .gg <- .admNodeGridNv(rep(as.integer(n_nodes), proj$r))
      zC  <- .gg$X %*% proj$Lr %*% t(proj$Q)
      zC  <- zC[, match(nms[iSc], proj$cn), drop = FALSE]
      wC  <- as.numeric(.gg$W / sum(.gg$W))
    } else if (!is.null(proj) && length(iSc) == proj$pc &&
               setequal(nms[iSc], proj$cn)) {
      # TRUNCATED margins: the projected measure lives on a polygon with kinks,
      # so no Gaussian rule fits it. Build its atoms on a fine grid -- arithmetic
      # only, no solves -- and recombine to the node count the rotated rule would
      # have used. Exact in the atoms' own moments, so the accuracy is the fine
      # grid's at a small rule's cost.
      # `fine` is settled at admission, where .admStrataProj() budgets it and
      # certifies the cloud it buys; 15 is only the fallback for a spec that
      # never went through there.
      .jf <- min(as.integer(proj$fine %||% 15L), 21L)
      .cl <- .admCovCloud(cov_dist, nms[iSc], Rm[iSc, iSc, drop = FALSE],
                          proj$A[match(nms[iSc], proj$cn), , drop = FALSE], .jf)
      .P  <- .admCovMomentBasis(
        .cl$su, .admCovMomentDegree(as.integer(n_nodes)^proj$r, proj$r))
      .rc <- .admCovRecombine(.P, .cl$w)
      zC  <- .cl$z[.rc$i, , drop = FALSE]; wC <- .rc$w
    } else if (length(iSc)) {
      .ng <- .adghNodeGrid(n_nodes, length(iSc))
      zC  <- .ng$X; wC <- as.numeric(.ng$W / sum(.ng$W))
      .Rss <- Rm[iSc, iSc, drop = FALSE]
      if (length(iSc) > 1L &&
          !isTRUE(all.equal(unname(.Rss), diag(length(iSc)), tolerance = 1e-12))) {
        .U <- tryCatch(chol(.Rss), error = function(e) NULL)
        if (is.null(.U))
          stop("admixr2: the declared correlation among the stratified ",
               "covariates is not positive definite, so it describes no ",
               "distribution to condition on.", call. = FALSE)
        zC <- zC %*% .U
      }
    } else { zC <- matrix(0, 1L, 0L); wC <- 1 }
    # AN ALREADY-CONDITIONED cov_dist (a dose-function node, a stratum) carries its
    # shift and shrinkage as latentMu/latentScale: z ~ N(mu0, D R D). Ignoring
    # them re-stratified from the UNCONDITIONAL law and threw the shift away.
    # zC has covariance R_SS here, so the affine map gives it Sg_SS.
    mu0 <- as.numeric(cov_dist[["latentMu"]] %||% numeric(d))
    sd0 <- as.numeric(cov_dist[["latentScale"]] %||% rep(1, d))
    Sg  <- Rm * tcrossprod(sd0)
    if (length(iSc)) {
      zC <- sweep(sweep(zC, 2L, sd0[iSc], "*"), 2L, mu0[iSc], "+")
    }
    # A BAND-truncated margin (doseBands) maps its node through its OWN
    # uniform, so zC is the band's score, not the latent the copula couples
    # through. Condition on the full-margin latent qnorm(pa + u (pb - pa)).
    zF <- zC
    for (k in seq_along(iSc)) {
      .bd <- cov_dist[[nms[iSc[k]]]][[".band"]]
      if (!is.null(.bd))
        zF[, k] <- stats::qnorm(.bd[1L] + .admCovU(zC[, k]) * (.bd[2L] - .bd[1L]))
    }
    nC <- nrow(zC)
    xC <- matrix(if (length(iSc)) vapply(seq_along(iSc), function(k)
      .admCovQuantile(cov_dist[[nms[iSc[k]]]],
        .admCovU(zC[, k])), numeric(nC)) else 0, nC, length(iSc))
    if (length(iSd)) {
      .dz <- .admCovDiscCells(cov_dist, nms[iSd])   # levels + probs, shared
      lvD <- .dz$lv; prD <- .dz$pr
      lgD <- as.matrix(expand.grid(lapply(lvD, seq_along), KEEP.OUT.ATTRS = FALSE))
      wD  <- Reduce(`*`, lapply(seq_along(iSd), function(k) prD[[k]][lgD[, k]]))
    } else { lvD <- list(); lgD <- matrix(0L, 1L, 0L); wD <- 1 }
    nD <- nrow(lgD)
    # --- the marginalised block ----------------------------------------------
    # Conditioning is a NO-OP wherever the latent blocks do not couple, and the stratum's remaining covariates
    # then keep their DECLARED specs -- exact, with no sample standing in for them. That is the common case.
    A <- if (length(iMc) && length(iSc))
      Sg[iMc, iSc, drop = FALSE] %*% solve(Sg[iSc, iSc, drop = FALSE]) else
      matrix(0, length(iMc), length(iSc))
    # an incoming shift/scale on the remaining block must ride the conditional
    # route too, or the declared-margin shortcut below drops it
    exact_marg <- (!length(A) || all(abs(A) < 1e-12)) &&
      all(mu0[iM] == 0) && all(sd0[iM] == 1)
    Rmm <- Rm[iM, iM, drop = FALSE]
    dep_marg <- length(iM) > 1L &&
      !isTRUE(all.equal(unname(Rmm), diag(length(iM)), tolerance = 1e-12))
    # a stratified covariate is held at a POINT, carried as a degenerate spec so covStrata() still shows it and
    # every consumer sees the same name set; `.point` is what .admCovDistDegenerate() reads. A stratum keeps the
    # stratified covariate in its own cov_dist ON PURPOSE -- a stratum is a range, and downstream code needs
    # every covariate in scope -- so presence of cov_dist cannot mean "there is something to marginalise".
    pt_spec <- function(v) list(.point = TRUE, quantile = local({ v <- as.numeric(v)
      function(u) rep(v, length.out = length(u)) }))
    if (!exact_marg) {
      Sc <- Sg[iMc, iMc, drop = FALSE] - A %*% Sg[iSc, iMc, drop = FALSE]
    }
    return(unlist(lapply(seq_len(nD), function(kd) lapply(seq_len(nC), function(kc) {
      cd_k <- list()
      for (k in seq_along(iSc)) cd_k[[nms[iSc[k]]]] <- pt_spec(xC[kc, k])
      for (k in seq_along(iSd)) cd_k[[nms[iSd[k]]]] <- pt_spec(lvD[[k]][lgD[kd, k]])
      if (exact_marg) {
        for (j in iM) cd_k[[nms[j]]] <- cov_dist[[nms[j]]]
        if (dep_marg) {
          Rk <- diag(length(nms)); Rk[iM, iM] <- Rmm
          dimnames(Rk) <- list(nms, nms)
          cd_k[["cor"]] <- Rk[names(cd_k), names(cd_k), drop = FALSE]
        }
      } else {
        # The closed-form Gaussian conditional of the CONTINUOUS block, carried
        # EXACTLY as a conditioned copula: z_M | z_S = z ~ N(A z, Sc) pointwise
        # in z, so the child is the DECLARED margins of the remaining block plus
        # the conditional correlation cov2cor(Sc) plus latentMu = A zC[kc, ].
        # Discrete margins keep their exact specs and are mapped from their own
        # uniform, which is what `discExact` (recomputed by the canon from the
        # child's `cor`) tells .admCovGrid it may enumerate.
        #
        # WHY NOT A SAMPLED CLOUD (the previous .admStrataJoint route): an opaque
        # sample publishes no latentR, so .admCovCollapse()/.admJointCollapse()
        # refused the child and every dose-rule/stratified unit fell
        # back to the full cov_nodes^p product grid. With latentR present the
        # low-rank design is admitted -- and sampling becomes exact, not a pool.
        mu <- mu0[iMc] + as.numeric(A %*% (zF[kc, ] - mu0[iSc]))
        for (k in seq_along(iMc)) cd_k[[nms[iMc[k]]]] <- cov_dist[[nms[iMc[k]]]]
        for (j in setdiff(iM, iMc)) cd_k[[nms[j]]] <- cov_dist[[nms[j]]]
        nk <- names(cd_k)          # margins only: taken BEFORE the metadata below joins
        # the same 1e-12 ridge the sampled route put on chol(Sc): a
        # near-singular Schur complement (|rho| -> 1) must stay positive
        # definite through cov2cor + chol, and latentScale strictly positive
        Sc <- Sc + diag(1e-12, nrow(Sc))
        Rk <- diag(length(nms)); Rk[iMc, iMc] <- stats::cov2cor(Sc)
        dimnames(Rk) <- list(nms, nms)
        cd_k[["cor"]] <- Rk[nk, nk, drop = FALSE]
        lmu <- numeric(length(nms)); names(lmu) <- nms
        lmu[nms[iMc]] <- mu
        cd_k[["latentMu"]] <- lmu[nk]
        # the conditional latent covariance Sc has diagonal != 1 -- that IS the
        # variance shrinkage of conditioning -- so it rides as a per-margin scale
        lsd <- rep(1, length(nms)); names(lsd) <- nms
        lsd[nms[iMc]] <- sqrt(diag(Sc))
        cd_k[["latentScale"]] <- lsd[nk]
      }
      cv <- c(stats::setNames(as.list(xC[kc, ]), nms[iSc]),
              stats::setNames(lapply(seq_along(iSd), function(k)
                lvD[[k]][lgD[kd, k]]), nms[iSd]))
      list(cov = cv[nms[iS]], cov_dist = cd_k,
           weight = wC[kc] * wD[kd],
           n_pool_cell = NA_integer_)
    })), recursive = FALSE))
  }

  # --- the pool -------------------------------------------------------------
  # ONE deterministic draw from the study's own covariate distribution, through exactly the sampler the fit
  # will use. Every stratum is then a SUBSET of this pool, so the strata cannot describe a different population
  # from the one declared. THE COST OF THIS ROUTE IS THE TAIL: no stratum can produce a covariate value beyond
  # the pool's own extremes, so the pool must be SIZED FOR THE CELLS, not the population -- a pool that is
  # ample overall can still be thin in a corner cell, and the corner cells carry the leverage.
  n_cell_max <- prod(vapply(seq_along(iS), function(k) {
    v <- cov_dist[[nms[iS[k]]]][["values"]]
    if (is.null(v)) as.integer(n_nodes) else length(v) }, integer(1)))
  n_pool <- max(as.integer(n_pool), 4096L * n_cell_max)
  pool <- .admCovRowsFor(cov_dist, n_pool, 0L)
  pool <- pool[, nms, drop = FALSE]

  # --- the bins -------------------------------------------------------------
  # A discrete covariate is cut at its levels; a continuous one into EQUIPROBABLE bins, so every stratum carries
  # the same number of subjects and the weights need no quadrature theory. Cutting on the pool's own quantiles
  # also gives a skewed covariate narrow bins where it is dense.
  cutone <- function(j) {
    x <- pool[, j]
    if (!is.null(cov_dist[[nms[j]]][["values"]])) {
      lv <- sort(unique(x))
      return(list(id = match(x, lv), k = length(lv)))
    }
    br <- stats::quantile(x, probs = seq(0, 1, length.out = n_nodes + 1L),
                          names = FALSE, type = 7)
    br[1L] <- -Inf; br[length(br)] <- Inf
    br <- unique(br)
    if (length(br) < 3L)
      bad("covariate ", sQuote(nms[j]), " takes too few distinct values to ",
          "cut into ", n_nodes, " strata.")
    list(id = as.integer(cut(x, breaks = br, labels = FALSE,
                             include.lowest = TRUE)), k = length(br) - 1L)
  }
  cuts <- lapply(iS, cutone)
  key  <- Reduce(function(a, b) (a - 1L) * b$k + b$id,
                 cuts[-1L], cuts[[1L]]$id)
  present <- sort(unique(key))
  if (length(present) < 2L)
    bad("stratifying on ", paste(sQuote(stratify), collapse = ", "),
        " produced a single stratum, so there is no contrast to gain from it.")

  # A cell resamples from the pool members that landed in it, so a thin cell resolves its own conditional
  # distribution coarsely -- and the thin cells are the EXTREME ones, where a covariate coefficient gets its
  # leverage. The same failure the SIR samplers report as a collapsed effective sample size.
  cnt <- tabulate(match(key, present), length(present))
  if (min(cnt) < 200L)
    bad("stratifying on ", paste(sQuote(stratify), collapse = ", "), " into ",
        length(present), " strata leaves only ", min(cnt), " of ", n_pool,
        " pooled draws in the smallest one, which is too few to resolve its ",
        "covariate distribution -- and the thin strata are the extreme ones, ",
        "where the coefficient gets its leverage.
",
        "  Use fewer strata (`strata_nodes`), stratify on fewer covariates, ",
        "or raise `n_pool`.")

  # --- one stratum per non-empty cell ---------------------------------------
  # The stratum's covariate distribution is the pool RESTRICTED to its cell -- the empirical conditional,
  # carrying every covariate jointly, so all of the dependence survives with no assumption about the sampler's
  # structure (the rejection/SIR idea used to sample vines conditionally, applied to the sampler's OUTPUT).
  lapply(present, function(kk) {
    idx <- which(key == kk)
    sub <- pool[idx, , drop = FALSE]
    # a deterministic resampler over the cell: whole ROWS, so the joint dependence within the stratum is carried
    # exactly. One uniform column indexes, so a Sobol stream walks the cell evenly.
    cd_k <- stats::setNames(lapply(nms, function(n) {
      list(quantile = local({ v <- sort(sub[, n])
        function(u) v[1L + pmin(floor(u * length(v)), length(v) - 1L)] })
      )}), nms)
    # sorted for the same reason as the exact branch above: the pool arrives in Sobol order and is indexed by
    # another Sobol stream
    jsort <- setdiff(seq_len(d), iS); if (!length(jsort)) jsort <- 1L
    sub <- sub[order(sub[, jsort[1L]]), , drop = FALSE]
    cd_k[["joint"]] <- local({ sub <- sub; nms <- nms
      function(u) {
        i <- 1L + pmin(floor(u[, 1L] * nrow(sub)), nrow(sub) - 1L)
        out <- sub[i, , drop = FALSE]; colnames(out) <- nms; out
      }})
    list(cov = stats::setNames(as.list(colMeans(sub[, iS, drop = FALSE])),
                               nms[iS]),
         cov_dist = cd_k,
         weight = length(idx) / nrow(pool),
         n_pool_cell = length(idx))
  })
}

#' Cut a covariate distribution into strata
#'
#' Shows the strata `datagen()` builds for a study declaring `stratify` --- the
#' covariate value each stratum is pinned at, its effective sample size, and the
#' distribution the remaining covariates follow *within* it. It is the way to
#' see what a stratification actually describes before a fit depends on it.
#'
#' Stratify on the covariates a source's own published model conditions on, and
#' leave the rest to be marginalised. A source that never fitted a covariate has
#' no contrast in it to report, and evaluating it at nodes that vary that
#' covariate manufactures a null one --- measured, with no sampling noise, as an
#' attenuation from 0.450 to 0.211 in the fitted coefficient.
#'
#' @param cov_dist A covariate specification, as given to a study --- see
#'   [covDraw()] for the full grammar.
#' @param stratify Character vector naming the covariates to stratify on. The
#'   rest are left in each stratum's own `cov_dist`, to be marginalised over
#'   their distribution **conditional** on that stratum.
#' @param n_nodes Strata per stratified covariate (default 9). A discrete
#'   covariate ignores it and is cut at its levels, exactly, with the level
#'   probabilities as weights.
#'
#'   For a continuous one it sets how finely the covariate is resolved, and the
#'   rule depends on what is known about the joint distribution. Where the
#'   latent structure is known --- an explicit `cor`, or no declared dependence,
#'   which IS independence --- each stratum is a Gauss-Hermite node, held at a
#'   POINT, and the remaining covariates follow their exact conditional law
#'   within it. An opaque `joint` sampler cannot be conditioned, and there the
#'   covariate is cut into that many equiprobable BINS instead, each described
#'   by the pool members that landed in it.
#'
#'   **This is a convergence parameter, not a modelling choice.** The
#'   well-defined object is the limit as the count grows; any finite value
#'   approximates it, and under misspecification the answer can jump between
#'   basins rather than drift. Raise it until the estimates stop moving rather
#'   than picking a value you like. Cost is `n_nodes^p` studies for `p`
#'   stratified covariates, so this is cheap in one covariate and expensive in
#'   three.
#'
#'   How much the objective depends on it turns on which rule applies. Where the
#'   latent structure is known — an explicit `cor`, or no declared dependence,
#'   which is independence — conditioning uses a Gauss-Hermite grid and the
#'   objective is stable: 0.03 units across counts of 5 to 100, so objective,
#'   AIC, BIC and likelihood ratios are comparable across resolutions.
#'
#'   A declared discrete covariate no longer forces the slow rule: as long as it
#'   is latently independent of the others it enumerates exactly at its levels,
#'   which took a study declaring one sex covariate from 515 units of movement,
#'   still rising at a count of 50, to 0.009.
#'
#'   An opaque `joint` sampler cannot be conditioned and falls back to
#'   equiprobable bins, where it is not stable: 51 units at a count of 100 and
#'   still moving, with the estimate itself wandering (0.681 at 5, 9, 15 and
#'   100; 0.697 at 50). There, raise the count until the estimates settle, and
#'   note that `anova()` refuses to compare two fits built at different ones.
#' @param cov_range Optional named list giving the range each stratified
#'   covariate was actually ENROLLED over, e.g. `list(WT = c(52, 118))` —
#'   publications routinely report a min-max or a median with an IQR.
#'   The margin is truncated as it stands and the correlated covariates are
#'   conditioned on the span, which is what `subgroup` does in [admStudy()];
#'   `range` there instead keeps a reported mean and SD inside the span.
#'
#'   Without it the strata are cut over the whole declared distribution, and a
#'   source is credited with evidence at covariate values it never sampled. The
#'   overstatement is exactly `var(declared) / var(enrolled)`: 3.4x for a source
#'   spanning ±1 SD, 12.4x at ±0.5 SD. Estimates stay correct — what inflates is
#'   confidence, and it only shows once a second source disagrees. Omitting it
#'   warns for that reason.
#'
#'   More strata resolve the covariate range more finely but do not buy
#'   accuracy, and each one costs a solve: on a matched one-covariate fit the
#'   coefficient came back at 0.7000 / 0.7002 / 0.7005 / 0.7005 for 3 / 4 / 10 /
#'   16 strata against a true 0.700, while the fit took 7.2 / 4.1 / 8.0 / 11.5
#'   seconds. Raise it when the covariate effect is strongly nonlinear over the
#'   range; the only hard limit is that a stratum must keep enough pooled draws
#'   to describe itself, which admixr2 checks.
#' @param n Total sample size to divide among the strata. The default of `1`
#'   returns the raw stratum weights.
#' @param n_pool Minimum size of the deterministic pool the strata are cut
#'   from. Each stratum's covariate distribution is that pool restricted to its
#'   own bin, so this sets how finely the within-stratum distribution is
#'   resolved --- and, because no stratum can produce a covariate value beyond
#'   the pool's extremes, how far into the tails it reaches. The pool is grown
#'   automatically with the number of strata, and a stratum left with too few
#'   draws is an error rather than a silently coarse answer; `n_pool_cell` in
#'   the result reports what each one got.
#'
#'   It applies only where a pool is used at all: an opaque `joint` sampler, or
#'   a stratified covariate latently correlated with a marginalised one. Where
#'   the conditional law is closed form the stratum carries the DECLARED specs
#'   themselves, no sample stands in for them, and `n_pool_cell` is `NA`.
#'
#' @return A list with one element per stratum, each containing `cov` (the
#'   value each stratified covariate is held at --- a quadrature node, a level,
#'   or a bin mean), `cov_dist` (the distribution of ALL covariates *within*
#'   that stratum, carrying the full joint dependence), `n` and `weight`.
#'
#' @examples
#' # a source that fitted weight but not renal function, the two correlated
#' st <- covStrata(list(WT   = list(mean = 72, sd = 15),
#'                      CRCL = list(mean = 90, sd = 22), cor = 0.7),
#'                 stratify = "WT", n_nodes = 4L, n = 300)
#' vapply(st, function(s) s$cov$WT, numeric(1))     # where each stratum sits
#' vapply(st, function(s) s$n, numeric(1))          # and how big it is
#'
#' # within a stratum, CRCL follows its CONDITIONAL distribution: a heavier
#' # stratum has a higher creatinine clearance, which is the whole point
#' vapply(st, function(s) mean(covDraw(s$cov_dist, n = 2000L)[, "CRCL"]),
#'        numeric(1))
#'
#' @seealso [covDraw()] to inspect a covariate specification, [datagen()] to
#'   generate the strata as studies.
#' @export
covStrata <- function(cov_dist, stratify, n_nodes = .ADM_STRATA_NODES, n = 1,
                      n_pool = 32768L, cov_range = NULL) {
  checkmate::assertNumber(n, lower = 0, finite = TRUE)
  st <- .admCovStrata(cov_dist, stratify, n_nodes, n_pool, cov_range)
  lapply(st, function(s)
    list(cov = s$cov, cov_dist = s$cov_dist, n = n * s$weight,
         weight = s$weight, n_pool_cell = s$n_pool_cell))
}

# Which ESTIMATED thetas parameterise a covariate's effect?
#
# `allCovs` reports which covariates a model READS, not which coefficients it ESTIMATED, and the difference
# decides whether that source carries any evidence about the covariate at all. A model containing `(WT/70)^0.75`
# reads WT while ASSERTING its coefficient -- the allometric convention -- and conditioning such a source credits it
# with evidence it never earned. Structural parsing cannot answer this reliably (the shortcut of "which thetas
# appear in the same assignment" is wrong for `cl <- exp(tcl + eta.cl) * (WT/70)^0.75`, where `tcl` shares the
# expression with WT and has nothing to do with it), so it is answered NUMERICALLY: theta parameterises the
# covariate's effect iff the MIXED second difference

#     [f(cov+h, th+d) - f(cov, th+d)] - [f(cov+h, th) - f(cov, th)]

# is non-zero -- iff changing theta changes what the covariate DOES. A literal exponent gives exactly zero; an
# estimated one does not.
## The model's parameter block, in the form the plain-R evaluator below wants.
## Returns NULL when the ui carries neither, which every caller treats as "give
## up" rather than as a model with no lines.
.admModelLines <- function(ui) {
  lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  ini <- tryCatch(ui$iniDf,   error = function(e) NULL)
  if (is.null(lst) || is.null(ini)) return(NULL)
  list(lst = lst, ini = ini,
       is_asgn = vapply(lst, function(e) is.call(e) && length(e) == 3L &&
                          (identical(e[[1L]], quote(`<-`)) ||
                           identical(e[[1L]], quote(`=`))), logical(1)),
       etas = unique(stats::na.omit(ini$name[!is.na(ini$neta1)])))
}

## Which assignment lines READ `cov`?
.admLinesReading <- function(ml, cov)
  which(ml$is_asgn & vapply(ml$lst, function(e)
    is.call(e) && length(e) == 3L && cov %in% all.vars(e[[3L]]), logical(1)))

## Run the model's parameter assignments in plain R -- no compile, no solve.
##
## Every eta at 0, every theta at its iniDf value unless `th_over` names it,
## every covariate at `cov_at`. Lines are evaluated in order and each result is
## bound, so a line may use an earlier one. A line that errors is skipped rather
## than fatal: half these models reference solved state (`linCmt()`, compartment
## amounts) that has no meaning outside a solve, and the covariate lines --
## which are the point -- evaluate fine without it.
##
## `cov_at` entries may be VECTORS, and then so is each returned value: R's
## arithmetic vectorises through the whole parameter block, which is what turns
## this into a covariate-effect curve for the price of one evaluation.
##
## Returns a list of `list(name = <lhs symbol>, value = <numeric>)` for the
## lines in `keep` (all when NULL), in model order, ONE ENTRY PER NAME: a model
## built in stages assigns `cl` twice and the LAST assignment is what the solve
## uses. Reduced here, not in a caller, because all three consumers need it and
## only one had it.
.admEvalModelLines <- function(ml, cov_at, th_over = list(), keep = NULL) {
  ev  <- new.env(parent = asNamespace("rxode2"))
  ini <- ml$ini
  for (i in seq_len(nrow(ini)))
    if (is.na(ini$neta1[i])) assign(ini$name[i], ini$est[i], ev)
  for (nm in names(th_over)) assign(nm, th_over[[nm]], ev)
  for (e in ml$etas) assign(e, 0, ev)
  for (nm in names(cov_at)) assign(nm, cov_at[[nm]], ev)
  out <- list()
  for (ii in seq_along(ml$lst)) {
    if (!isTRUE(ml$is_asgn[ii])) next
    # A PLAIN SYMBOL ON THE LEFT, or skip the line. `f(depot) <- F1` and
    # `d/dt(central) <- ...` are assignments whose target is a CALL, and
    # as.character() flattens those to c("f", "depot") and
    # c("/", "d", "dt(central)"): assign() then warns that only the first
    # element is used, and the length-2 `name` reaches the effect panel, where
    # vapply(..., character(1)) errors and takes the whole panel out. The
    # derivative lines were protected only by accident, their right-hand sides
    # referencing solved state that fails to evaluate first.
    if (!is.name(ml$lst[[ii]][[2L]])) next
    v <- tryCatch(eval(ml$lst[[ii]][[3L]], ev), error = function(e) NULL)
    if (is.null(v)) next
    nm <- as.character(ml$lst[[ii]][[2L]])
    assign(nm, v, ev)
    if (is.null(keep) || ii %in% keep)
      out[[length(out) + 1L]] <- list(name = nm, value = v)
  }
  if (length(out) < 2L) return(out)
  .nm <- vapply(out, `[[`, "", "name")
  out[rev(!duplicated(rev(.nm)))]
}

## The covariates a model reads, or `default` where there is no model to ask.
## `ui$allCovs` throws on a half-built ui, and its nine readers wrapped it
## inconsistently -- some falling back to character(0), some to NULL, which
## differ under `length()`. The fallback stays the caller's choice.
.admAllCovs <- function(ui, default = character(0))
  tryCatch(ui$allCovs, error = function(e) default)

## A nominal value for every covariate the model reads: the declared median
## where there is one, and 1 where there is not -- never 0, which would collapse
## a multiplicative term and make the difference below read as "no effect".
.admCovNominal <- function(ui, cov_dist = NULL) {
  covs <- .admAllCovs(ui)
  stats::setNames(lapply(covs, function(nm) {
    sp <- if (!is.null(cov_dist)) cov_dist[[nm]] else NULL
    v  <- if (!is.null(sp)) tryCatch(.admCovQuantile(sp, 0.5),
                                     error = function(e) NULL) else NULL
    if (is.null(v) || !is.finite(v) || v == 0) 1 else as.numeric(v)
  }), covs)
}

.admCovCoefThetas <- function(ui, cov, cov_dist = NULL, tol = 1e-8) {
  ml <- .admModelLines(ui)
  if (is.null(ml)) return(NULL)
  ini <- ml$ini
  th <- ini[is.na(ini$neta1) & is.na(ini$err) & !ini$fix, , drop = FALSE]
  if (!nrow(th)) return(character(0))
  hit <- .admLinesReading(ml, cov)
  if (!length(hit)) return(character(0))
  base_cov <- .admCovNominal(ui, cov_dist)
  ev_at <- function(cov_val, th_over) {
    vals <- .admEvalModelLines(
      ml, utils::modifyList(base_cov, stats::setNames(list(cov_val), cov)),
      th_over, keep = hit)
    # Length-1 and finite only: a line that came back as a vector or an NaN is
    # not a scalar effect to difference, and the caller compares lengths.
    v <- lapply(vals, `[[`, "value")
    as.numeric(unlist(v[vapply(v, function(z)
      length(z) == 1L && is.finite(z), logical(1))]))
  }
  x0 <- base_cov[[cov]] %||% 1
  x1 <- x0 * 1.05
  f00 <- ev_at(x0, list()); f10 <- ev_at(x1, list())
  if (!length(f00) || length(f00) != length(f10)) return(character(0))
  # ON THE LOG SCALE, and that is the whole test rather than a detail. These models are multiplicative, so a
  # SCALE parameter does change the covariate's ABSOLUTE effect (in cl = exp(tcl + eta) * (WT/70)^0.75, raising
  # tcl raises the number of L/h a 10% weight change buys), which would wrongly flag tcl as WT's coefficient.
  # What tcl leaves alone is the RELATIVE effect: d(log f)/d(log WT) is 0.75 whatever tcl is.
  lg <- function(a, b, c_, d_) {           # log where every arm is positive
    if (all(c(a, b, c_, d_) > 0)) list(log(a), log(b), log(c_), log(d_))
    else list(a, b, c_, d_)
  }
  keep <- vapply(seq_len(nrow(th)), function(i) {
    nm <- th$name[i]
    ov <- stats::setNames(list(th$est[i] + 1e-3 * max(abs(th$est[i]), 1)), nm)
    f01 <- ev_at(x0, ov); f11 <- ev_at(x1, ov)
    if (length(f01) != length(f00) || length(f11) != length(f00)) return(FALSE)
    z <- lg(f00, f10, f01, f11)
    d0 <- z[[2L]] - z[[1L]]; d1 <- z[[4L]] - z[[3L]]
    any(abs(d1 - d0) > tol * pmax(abs(d0), 1e-12))
  }, logical(1))
  th$name[keep]
}

# Apply a study's `cov_range` when it conditions on NOTHING, and take it off the study.
#
# `cov_range` is read in exactly one place, .admCovStrata(), so a study that
# was never cut into nodes kept the field and nothing ever truncated anything: the
# `range` a source reported was accepted, documented as truncating the margin
# "whether that covariate ends up conditional or marginal", and then silently
# dropped for precisely the marginal case.
.admStudyApplyRange <- function(s, nm) {
  cr <- s[["cov_range"]]
  if (is.null(cr)) return(s)
  s[["cov_range"]] <- NULL
  if (is.null(s[["cov_dist"]])) return(s)
  # sub(), because every error .admCovApplyRange() raises already starts
  # "admixr2: " and the user was reading it twice.
  s[["cov_dist"]] <- tryCatch(
    .admCovApplyRange(s[["cov_dist"]], cr),
    error = function(e)
      stop("admixr2: study '", nm, "': ",
           sub("^admixr2: ", "", conditionMessage(e)), call. = FALSE))
  s
}

# The span a study's nodes should sit on, or NULL to keep the product grid.
#
# Needs BOTH models to collapse, and the truncated margins the nodes are cut
# from. Lognormal only: with normal margins the logs are skewed and the Gaussian
# rule carries a bias no node count removes (#148).
.admStrataProj <- function(s, src_ui, stratify) {
  ana <- s[[".adm_ana_ui"]]
  if (is.null(ana) || is.null(src_ui) || !length(stratify)) return(NULL)
  cd <- .admCovDistCanon(.admCovApplyRange(s[["cov_dist"]], s[["cov_range"]]))
  cn <- Filter(function(v) is.null(cd[[v]][["values"]]), .admCovSpecNames(cd))
  if (length(cn) < 3L) return(NULL)            # J^2 saves nothing below three
  # The span itself is found on the UNtruncated margins, where the latent map is
  # linear and .admCovCollapse() can read a loading off it. A `range` only
  # reshapes the measure on that span, which the recombined rule handles.
  # ... and an ENROLLED margin is read on its parent there, for the same
  # reason: bounded through its own uniform, it reshapes the measure and
  # leaves the directions where they were.
  cd0 <- .admCovUnenrol(.admCovDistCanon(s[["cov_dist"]]))
  if (!all(vapply(cn, function(v) !is.null(cd0[[v]][["meanlog"]]), logical(1))))
    return(NULL)
  .tr <- !all(vapply(cn, function(v) !is.null(cd[[v]][["meanlog"]]), logical(1)))
  ctl <- tryCatch(adghControl(studies = list(), print = 0L),
                  error = function(e) NULL)
  if (is.null(ctl)) return(NULL)
  # The SOURCE model is published and does not move during the fit, so its one
  # direction is enough. The ANALYSIS model is what the optimizer is estimating,
  # so it contributes every direction its free coefficients can reach.
  dirs <- list(
    tryCatch(.admCovDirections(src_ui, .admDriverPinfo(src_ui, ctl), cd0),
             error = function(e) NULL),
    tryCatch(.admCovReachable(ana, .admDriverPinfo(ana, ctl), cd0),
             error = function(e) NULL))
  if (any(vapply(dirs, is.null, logical(1)))) return(NULL)
  sp <- .admCovSpan(dirs, dirs[[1L]]$Rc, dirs[[1L]]$pc)
  if (is.null(sp)) return(NULL)
  sp$trunc <- .tr
  # The same span written in log(x): untruncated, z = (log x - meanlog)/sdlog,
  # so a latent loading q is the log(x) loading q/sdlog. Taken from the
  # UNtruncated spec, which is where that relation holds.
  .sd <- vapply(sp$cn, function(v) cd0[[v]][["sdlog"]] %||% NA_real_, 0)
  if (anyNA(.sd) || any(.sd <= 0)) return(NULL)
  sp$A <- sp$Q / .sd
  # A truncated span pays for a fine cloud. Budget and CERTIFY it here, after
  # `A` exists and while declining still means the product grid rather than a
  # multi-gigabyte allocation, or an uncertified rule, mid-fit.
  if (.tr) {
    .nn <- .admStrataNodes(s)
    .jb <- .admCovFineJ(length(sp$cn), sp$r, .nn)
    if (is.null(.jb)) return(NULL)
    .ix <- match(sp$cn, dirs[[1L]]$cn)
    .ct <- tryCatch(.admCovCloudCertify(
      cd, sp$cn, dirs[[1L]]$Rc[.ix, .ix, drop = FALSE], sp$A, sp$r, .nn, .jb),
      error = function(e) NULL)
    if (is.null(.ct)) return(NULL)
    sp$fine <- .ct$j; sp$cloud_err <- .ct$cloud; sp$recomb_err <- .ct$recomb
  }
  sp
}

# Expand every study carrying `stratify` into one ordinary study per stratum.
#
# The output is plain studies -- own `n`, own `cov`, own `cov_dist` -- so the generator and the estimator both
# treat them as unrelated sources. `n_k = w_k * n` is the stratum's effective size, deliberately not rounded:
# it is a quadrature weight standing in for a stratum size, and rounding would break sum(n_k) = n. A source
# that publishes REAL subgroups reports their real sizes, which beat quadrature weights.
.admExpandStrata <- function(studies, study_names, model = NULL) {
  # DERIVED BY DEFAULT. Whether a covariate is conditional or marginal is a
  # property of the SOURCE'S OWN MODEL -- it is conditional when that model
  # estimated its coefficient -- so admixr2 works it out instead of asking.
  # Requiring `stratify` made the safe configuration opt-in and the risky one
  # the default: with nothing conditional, a covariate every study marginalises is
  # not identified against a random effect on the same parameter, and over 720
  # replicates the likelihood-ratio test was sized 0.125 against a nominal
  # 0.05 -- 0.058 once conditional.
  #
  # There is NO user option, and the derivation happens in .admMaterialise():
  # that is where a source's own model is known, and it resolves the conditional set
  # before any spec reaches here. So a study arriving with no `stratify` at all
  # has not opted in, and is left marginal over whatever it declared.
  #
  # IT USED TO DERIVE HERE TOO, from `!is.null(model) && !is.null(cov_dist)`,
  # which caught the one caller that cannot have opted in: `datagen()` always
  # passes its `model` argument, so a plain generated study with a covariate
  # distribution came back as nine quadrature nodes named `s_s1 ... s_s9`, two
  # of them holding n = 0 and all of them costing a solve -- and
  # `datagen(st, mod)[[1L]]` then returned a node where the caller wrote a
  # study. `datagen()` documents its E/V as MARGINAL over the distribution,
  # which is what a publication reports, and that is again true.
  has <- vapply(studies, function(s) {
    st <- s[["stratify"]]
    if (identical(st, FALSE)) return(FALSE)
    !is.null(st)
  }, logical(1))
  .rng <- vapply(studies, function(s) !is.null(s[["cov_range"]]), logical(1))
  if (!any(has) && !any(.rng))
    return(list(studies = studies, names = study_names))
  out <- list(); nms <- character(0); .no_range <- list()
  for (i in seq_along(studies)) {
    s <- studies[[i]]; nm <- study_names[[i]]
    if (!isTRUE(has[[i]])) {
      out[[length(out) + 1L]] <- .admStudyApplyRange(s, nm)
      nms <- c(nms, nm); next
    }
    # `stratify = TRUE` derives the split FROM THE SOURCE MODEL: a covariate is
    # stratified when this study's own model estimated its coefficient, and
    # marginalised when it did not. Every failure here is an error, because
    # asking for the derivation and getting nothing back IS a mistake -- the
    # study that said nothing at all took the branch above.
    if (isTRUE(s[["stratify"]])) {
      m <- s[["model"]] %||% model
      # AN rxUi COUNTS, and admStudy() only ever supplies one; rxode2::rxode2() is idempotent on a ui, so
      # demanding a function here rejected the whole admStudy() route.
      if (!is.function(m) && !inherits(m, "rxUi"))
        stop("admixr2: study '", nm, "' asks for `stratify = TRUE`, which is ",
             "derived from that study's own data-generating model, but no ",
             "`model` was supplied for it.", call. = FALSE)
      .ui_s <- tryCatch(suppressMessages(rxode2::rxode2(m)),
                        error = function(e) NULL)
      cvs <- if (is.null(.ui_s)) NULL else .ui_s$allCovs
      if (is.null(cvs))
        stop("admixr2: study '", nm, "' asks for `stratify = TRUE` but its ",
             "model could not be parsed to find which covariates it reads.",
             call. = FALSE)
      keep <- intersect(.admCovSpecNames(s[["cov_dist"]]), cvs)
      if (!length(keep))
        stop("admixr2: study '", nm, "' asks for `stratify = TRUE`, but its ",
             "data-generating model reads none of the covariates its ",
             "`cov_dist` declares", if (length(cvs))
               paste0(" (model reads: ", paste(cvs, collapse = ", "), ")"),
             ". There is no contrast to stratify on; drop `stratify`, and the ",
             "study is generated marginal over the distribution instead.",
             call. = FALSE)
      # ESTIMATED, not merely READ. Weight at a fixed allometric exponent is
      # read by the model and carries no fitted effect to recover: conditioning on
      # it buys strata and no evidence, and credits the source with
      # information it never earned. This is the rule `admStudy()` documents
      # and the rule .admStudyBandNames() derives with, so the one path a user
      # can reach and the one an internal caller can reach agree.
      .est <- vapply(keep, function(cv) length(.admCovCoefThetas(
        .ui_s, cv, s[["cov_dist"]])) > 0L, logical(1))
      if (!any(.est))
        stop("admixr2: study '", nm, "' asks for `stratify = TRUE`, but its ",
             "model ASSERTS the coefficient of ",
             paste(sQuote(keep), collapse = ", "),
             " rather than estimating it (a fixed exponent or a fix()ed ",
             "theta). A source that fixed a covariate's coefficient carries ",
             "no evidence about that covariate, so there is no contrast to ",
             "extract; drop `stratify` and the study is generated marginal ",
             "over the distribution instead.", call. = FALSE)
      if (!all(.est))
        message("admixr2: study '", nm, "': not stratifying on ",
                paste(sQuote(keep[!.est]), collapse = ", "),
                " -- the model asserts ",
                if (sum(!.est) == 1L) "its coefficient" else "their coefficients",
                " rather than estimating ",
                if (sum(!.est) == 1L) "it." else "them.")
      s[["stratify"]] <- keep[.est]
    }
    if (is.null(s[["cov_dist"]]))
      stop("admixr2: study '", nm, "' declares `stratify` but no `cov_dist`. ",
           "Stratifying needs the covariate distribution the strata are cut ",
           "from.", call. = FALSE)
    if (!is.null(s[["observations"]]))
      stop("admixr2: study '", nm, "' declares both `stratify` and ",
           "`observations`. A multi-output study is already a list of blocks ",
           "and nothing downstream defines the product of the two.",
           call. = FALSE)
    n_tot <- s[["n"]]
    if (is.null(n_tot) || !is.finite(n_tot) || n_tot <= 0)
      stop("admixr2: study '", nm, "' declares `stratify` but has no positive ",
           "`n` to divide among the strata.", call. = FALSE)
    # CONTINUOUS ONLY, which is why `.node_cv` is derived here. A discrete
    # margin is enumerated at its declared LEVELS, so a `range` buys nothing
    # and the warning's premise is false -- yet it fired for every source
    # estimating a discrete effect, asking for a span for a two-level factor.
    .cdk <- .admCovDistCanon(s[["cov_dist"]])
    .node_cv <- Filter(function(cv) is.null(.cdk[[cv]][["values"]]),
                       s[["stratify"]])
    .miss <- setdiff(.node_cv, c(names(s[["cov_range"]]), .admCovEnrolled(.cdk)))
    if (length(.miss)) .no_range[[nm]] <- .miss
    # SPAN(source, analysis) where both collapse and the margins are lognormal.
    # The source model is this study's own; the analysis model rides on the spec
    # because only .admMaterialise() knows it. NULL means no span and the
    # product grid, exactly as before.
    .proj <- .admStrataProj(s, model, s[["stratify"]])
    stl <- .admCovStrata(s[["cov_dist"]], s[["stratify"]],
                         .admStrataNodes(s),
                         warn_range = FALSE,
                         cov_range = s[["cov_range"]], proj = .proj)
    # `stratify = character(0)` reached .admCovStrata's `if (!length(stratify)) return(NULL)` and the loop below
    # then ran zero times, DROPPING the study -- the one malformed `stratify` that did not error.
    if (!length(stl))
      stop("admixr2: study '", nm, "' declares `stratify` but it names no ",
           "covariate, so the study would be dropped rather than cut into ",
           "nodes. Give ",
           "a covariate name, or remove `stratify`.", call. = FALSE)
    .Jk <- .admStrataNodes(s)
    for (k in seq_along(stl)) {
      sk <- s
      sk[["stratify"]] <- NULL; sk[["strata_nodes"]] <- NULL
      sk[["cov_range"]] <- NULL
      sk[[".adm_ana_ui"]] <- NULL     # the design is cut; it travels no further
      # carried so the fit can refuse to be compared against one built at a different resolution -- the
      # objective is J-dependent
      sk[[".adm_strata_nodes"]] <- .Jk
      # WHOSE STRATUM THIS IS, and WHICH COVARIATES IT WAS CUT ON, recorded
      # where it is known rather than re-derived by six readers downstream.
      # `sub("_s[0-9]+$", "", nm)` merged two genuinely distinct studies a user
      # happened to name `a_s1` and `a_s2` into one source, mixing their
      # observed moments by the law of total variance; and with nothing saying
      # which covariate a point spec is a NODE of, a source cut at
      # `strata_nodes <= 8` was read as a handful of reported levels -- the
      # axis ticked at the quadrature grid, one dot per node, and levels
      # "nobody enrolled" greyed out.
      sk[[".adm_source"]] <- nm
      sk[[".adm_strata_covs"]] <- s[["stratify"]]
      # WHICH OF THEM ARE QUADRATURE NODES, which is the distinction the axis
      # turns on. A DISCRETE margin is enumerated exactly: one stratum per
      # declared level, and those levels are values the paper reported. A
      # CONTINUOUS one is cut into `strata_nodes` nodes, which are admixr2's
      # own discretisation of a distribution and not anything the source said.
      if (length(.node_cv)) sk[[".adm_node_covs"]] <- .node_cv
      # a stratum's own point value for the stratified covariates, merged over any `cov` the study already set
      # for covariates it does not stratify on
      sk[["cov"]] <- utils::modifyList(as.list(s[["cov"]] %||% list()),
                                       stl[[k]]$cov)
      sk[["cov_dist"]] <- stl[[k]]$cov_dist          # NULL if all stratified
      sk[["n"]] <- n_tot * stl[[k]]$weight
      out[[length(out) + 1L]] <- sk
      nms <- c(nms, sprintf("%s_s%d", nm, k))
    }
  }
  # SAID ONCE, for the whole set: which sources are being scored over the full
  # declared distribution rather than the span they reported enrolling.
  if (length(.no_range)) {
    .cv <- sort(unique(unlist(.no_range, use.names = FALSE)))
    warning("admixr2: ", length(.no_range),
            if (length(.no_range) == 1L) " source is" else " sources are",
            " conditioned over the FULL declared distribution of ",
            paste(sQuote(.cv), collapse = ", "), ", because no `range` was ",
            "given for ", if (length(.cv) == 1L) "it" else "them", " (",
            paste(sprintf("%s: %s", names(.no_range),
                          vapply(.no_range, paste, "", collapse = "/")),
                  collapse = "; "),
            "). A source is then credited with evidence at covariate values it ",
            "may never have enrolled: the overstatement is ",
            "var(declared)/var(enrolled), 3.4x for a source spanning +/-1 SD. ",
            "Give the span each paper reports, e.g. `range = list(", .cv[1L],
            " = c(min, max))`, or `subgroup = ` if the source is only part ",
            "of the declared population.", call. = FALSE)
  }
  names(out) <- nms
  list(studies = out, names = nms)
}

# The stratum sampler: one row of the conditional sample per supplied uniform,
# with the discrete and point margins mapped from their own uniforms.
#
# Factored out so .admCovDistDrop() can rebuild it on a reduced name set rather
# than wrap a closure whose row-index column it might be removing.
.admStrataJoint <- function(X, nk, cn, cds) {
  jc    <- match(cn[1L], nk)
  other <- setdiff(seq_along(nk), match(cn, nk))
  function(u) {
    i <- 1L + pmin(floor(u[, jc] * nrow(X)), nrow(X) - 1L)
    out <- matrix(0, nrow(u), length(nk), dimnames = list(NULL, nk))
    out[, cn] <- X[i, , drop = FALSE]
    for (k in other) out[, k] <- .admCovQuantile(cds[[k]], u[, k])
    out
  }
}

# Product grid over several covariates: every combination, weights multiplied.
#
# DEPENDENT COVARIATES. A `joint` sampler maps INDEPENDENT uniforms to dependent covariate values -- that is
# what a copula is, so a product grid in u-space is exact for any joint distribution: the weights genuinely
# factorise there, and the dependence is carried entirely by the map. A SMOLYAK SPARSE GRID over the continuous
# margins, crossed with the discrete ones enumerated exactly.
#
# WHY THIS REPLACED THE "taylor" DESIGN. It was derived as a second-order moment expansion but IS a cubature
# rule, exactly Smolyak LEVEL 2 -- level 3 at p = 4, rho = 0.85 is 49 points against the product grid's 81 and
# 44x more accurate on the mean. The price is SIGNED weights: sum(W) is exactly 1 at every level, but sum|W| is
# 1.0 at level 2 and up to 4.1 at level 3, so solver noise is amplified by that factor.
#
# Returns list(X, W, z) exactly as .admCovGrid does, so every consumer -- the moments, the omega chain, the ADF
# weight, the shift certificate -- takes it unchanged.
.ADM_SPARSE_GROWTH <- c(1L, 3L, 5L, 7L, 9L)

.admCovSparseGrid <- function(cov_dist, level = 3L, n_nodes = NULL) {
  cov_dist <- .admCovDistCanon(cov_dist)
  nms <- .admCovSpecNames(cov_dist)
  d   <- length(nms)
  if (!d) return(NULL)
  level <- as.integer(level)
  if (!is.finite(level) || level < 2L || level > length(.ADM_SPARSE_GROWTH))
    stop("admixr2: `cov_sparse_level` must be an integer between 2 and ",
         length(.ADM_SPARSE_GROWTH), "; got ", format(level), ".",
         call. = FALSE)
  # Discrete margins are enumerated at their levels and crossed in, exactly as the product grid does.
  disc <- vapply(nms, function(n) !is.null(cov_dist[[n]][["values"]]),
                 logical(1))
  cn <- nms[!disc]; dn <- nms[disc]
  dc <- length(cn)
  if (!dc) return(.admCovGrid(cov_dist, n_nodes %||% 7L))
  # An opaque `joint` sampler is refused: the canoniser early-returns before recording `latentR`, so the
  # rotation below would read a dependent distribution as independent.
  Rz <- cov_dist[["latentR"]]
  if (is.null(Rz) && is.function(cov_dist[["joint"]]) && length(nms) > 1L)
    stop("admixr2: cov_integration = \"sparse\" cannot integrate a covariate ",
         "distribution supplied as a `joint` sampler -- the sparse rule needs ",
         "the latent correlation and an opaque closure does not report one. ",
         "Declare it with `cor` (or `rho`/`Sigma`), which admixr2 builds its ",
         "own sampler from, or use cov_integration = \"on\".",
         call. = FALSE)
  # The refusal, the correlation block and the discrete enumeration all come from .admCovLatentBlock, shared
  # with the two collapses.
  .lb <- .admCovLatentBlock(cov_dist, nms, cn, dn, Rz)
  if (is.null(.lb))
    stop("admixr2: this covariate distribution cannot be integrated on a ",
         "sparse grid -- either a DISCRETE covariate is latently correlated ",
         "with ANOTHER MARGIN, or the declared correlation is not positive ",
         "definite. A level is a latent-normal interval rather than a point: ",
         "correlation with a continuous margin makes the continuous ",
         "conditional differ from cell to cell, so one shared design is the ",
         "wrong design in every cell, and correlation with another discrete ",
         "margin changes the joint cell probabilities, which the exact ",
         "enumeration of the levels does not carry. Use cov_integration = ",
         "\"on\", or declare the discrete covariate independent of the ",
         "other margins.", call. = FALSE)
  Rc <- .lb$Rc
  # Rotate onto the eigenvectors of the latent correlation, so the rule runs along the directions the
  # distribution actually varies in. At Rc = I this is the identity.
  Arot <- diag(1, dc)
  if (dc > 1L && max(abs(Rc[lower.tri(Rc)])) > 0) {
    ez <- eigen(Rc, symmetric = TRUE)
    if (min(ez$values) <= -1e-8)
      stop("admixr2: the covariate correlation implied by `cov_dist` is not ",
           "positive semi-definite (smallest eigenvalue ",
           format(min(ez$values)), "), so it describes no distribution.",
           call. = FALSE)
    Arot <- ez$vectors %*% diag(sqrt(pmax(ez$values, 0)), dc)
  }
  sm <- .admSparseNodes(dc, level)
  Z  <- sm$X %*% t(Arot)
  Xc <- .admCovXFromZ(cov_dist, cn, Z)
  if (!all(is.finite(Xc)))
    stop("admixr2: the sparse grid produced non-finite covariate values -- a ",
         "margin's quantile function saturated at a tail node. Lower ",
         "`cov_sparse_level`, or give a margin that is finite there.",
         call. = FALSE)
  Wc <- sm$W
  if (length(dn)) {
    nq <- nrow(Xc); nl <- nrow(.lb$cells)
    ix <- rep(seq_len(nq), times = nl); il <- rep(seq_len(nl), each = nq)
    X  <- cbind(Xc[ix, , drop = FALSE],
                .lb$cells[il, , drop = FALSE])[, nms, drop = FALSE]
    W  <- Wc[ix] * .lb$pcell[il]
    Zo <- Z[ix, , drop = FALSE]
  } else {
    X <- Xc[, nms, drop = FALSE]; W <- Wc; Zo <- Z
  }
  list(X = X, W = W / sum(W), z = Zo)
}

# The Smolyak combination rule over `d` standard-normal dimensions.
#
#   A(d, L) = sum over multi-indices i with L-d+1 <= |i| <= L of
#             (-1)^(L-|i|) * choose(d-1, L-|i|) * (U^{i_1} x ... x U^{i_d})
#
# with L = d + level - 1 and U^k the .ADM_SPARSE_GROWTH[k]-point Gauss-Hermite rule. Level 2 reproduces the
# axial rule exactly. Points are merged BY VALUE, so the centre node has to be snapped to exactly zero:
# .adghNodes1 returns it as ~1e-16 out of the eigen decomposition, else the same point arrives under several
# keys and the grid comes back with spurious rows carrying split weights.

# The admissible multi-indices for the Smolyak rule, WITHOUT the level^d tensor product .admSparseNodes used to
# build before filtering it down: level^d at level = 5 and d = 12 is 244M rows, built and thrown away almost
# entirely per study. Since each i_j >= 1, sum(i) >= d already, so admissible sums sit in [max(level, d),
# d+level-1], a band whose index count grows POLYNOMIALLY in d for fixed level -- built one dimension at a
# time, dropping any partial row that can't reach that band from the dimensions still to come.
.admSparseIdx <- function(d, level, Lo, Hi) {
  cur <- matrix(integer(0), 1L, 0L)   # one empty partial row to start from
  cs  <- 0L                           # its running sum
  for (j in seq_len(d)) {
    rem <- d - j                      # dimensions still to place after this one
    parts <- vector("list", level); sums <- vector("list", level)
    for (v in seq_len(level)) {
      s <- cs + v
      keep <- s + rem * 1L <= Hi & s + rem * level >= Lo
      if (!any(keep)) next
      parts[[v]] <- cbind(cur[keep, , drop = FALSE], v)
      sums[[v]]  <- s[keep]
    }
    cur <- do.call(rbind, parts)
    if (is.null(cur) || !nrow(cur)) return(matrix(integer(0), 0L, d))
    cs <- unlist(sums, use.names = FALSE)
  }
  cur[cs >= Lo & cs <= Hi, , drop = FALSE]
}

.admSparseNodes <- function(d, level) {
  L   <- d + level - 1L
  idx <- .admSparseIdx(d, level, L - d + 1L, L)
  gs  <- lapply(.ADM_SPARSE_GROWTH[seq_len(level)], function(n) {
    g <- .adghNodes1(n); g$x[abs(g$x) < 1e-12] <- 0; g })
  env <- new.env(hash = TRUE, parent = emptyenv())
  for (r in seq_len(nrow(idx))) {
    i  <- idx[r, ]
    cf <- (-1)^(L - sum(i)) * choose(d - 1L, L - sum(i))
    if (cf == 0) next
    gk <- gs[i]
    gg <- as.matrix(expand.grid(lapply(gk, function(g) seq_along(g$x)),
                                KEEP.OUT.ATTRS = FALSE))
    for (t in seq_len(nrow(gg))) {
      x  <- vapply(seq_len(d), function(j) gk[[j]]$x[gg[t, j]], numeric(1))
      w  <- prod(vapply(seq_len(d), function(j) gk[[j]]$w[gg[t, j]],
                        numeric(1)))
      ky <- paste(sprintf("%.12g", x), collapse = "|")
      env[[ky]] <- (env[[ky]] %||% 0) + cf * w
    }
  }
  ks <- ls(env)
  W  <- vapply(ks, function(k) env[[k]], numeric(1))
  ok <- abs(W) > 1e-14
  X  <- do.call(rbind, lapply(ks[ok], function(k)
    as.numeric(strsplit(k, "|", fixed = TRUE)[[1L]])))
  list(X = matrix(X, sum(ok), d), W = unname(W[ok]))
}

# The deterministic verification reference used by both .admCovCollapse (over
# the covariate block alone) and .admJointCollapse (over the covariate AND eta
# block together): a Gauss-Hermite product rule where it is affordable, the
# Smolyak sparse rule otherwise. Returns list(X, W) with W already unit-sum,
# or NULL if neither rule is usable at this d and n_ver -- callers differ on
# what NULL means, so that choice stays with them.
.admVerifyGrid <- function(d, n_ver, level = .ADM_JOINT_VER_LEVEL) {
  mv <- min(40L, as.integer(floor(n_ver^(1 / d))))
  gv <- NULL
  if (mv >= 15L) gv <- tryCatch(.adghNodeGrid(mv, d), error = function(e) NULL)
  if (is.null(gv))
    gv <- tryCatch(.admSparseNodes(d, level), error = function(e) NULL)
  if (is.null(gv) || is.null(gv$X) || !nrow(gv$X) ||
      !all(is.finite(gv$X)) || !all(is.finite(gv$W)) || sum(gv$W) <= 0)
    return(NULL)
  list(X = gv$X, W = gv$W / sum(gv$W))
}

# Call a user-supplied `joint` sampler and hold it to its contract.
#
# Shared by both sites in .admCovGrid that call it. The contract is a DECISION -- one row per supplied uniform,
# named columns, exactly the declared name set.
.admCovJointEval <- function(jf, u, nms) {
  d <- length(nms)
  X <- tryCatch(as.matrix(jf(u)), error = function(e)
    stop("admixr2: cov_dist$joint failed on the ", nrow(u), " x ", d,
         " grid of uniforms: ", conditionMessage(e), call. = FALSE))
  if (!is.matrix(X) || nrow(X) != nrow(u) || is.null(colnames(X)) ||
      !setequal(colnames(X), nms))
    stop("admixr2: cov_dist$joint must return one ROW per supplied uniform ",
         "row, with columns ", paste(sQuote(nms), collapse = ", "), ".",
         call. = FALSE)
  X[, nms, drop = FALSE]
}

.admCovGrid <- function(cov_dist, n_nodes) {
  cov_dist <- .admCovDistCanon(cov_dist)
  nms <- .admCovSpecNames(cov_dist)
  jf  <- cov_dist[["joint"]]
  if (is.function(jf)) {
    d  <- length(nms)
    # A DISCRETE margin cannot ride the Gauss-Hermite grid once the covariates are DEPENDENT: the sampler mixes
    # the uniforms before mapping them to levels, so fixing a discrete covariate's INPUT uniform does not fix
    # its OUTPUT level (measured: a covariate declared 0.55/0.45 came off the grid at 0.477). That case
    # switches integration rule instead: an equal-weight low-discrepancy pool drawn through the sampler itself.
    disc <- vapply(nms, function(n) !is.null(cov_dist[[n]][["values"]]),
                   logical(1))
    # ... unless the sampler maps that margin straight from its own uniform, which admixr2 records when it
    # builds the copula -- see .admCovDiscExact(). A POINT margin (a stratified/banded covariate pinned by
    # .admCovStrata) is the same case with ONE level: enumerate it exactly instead of spending n_nodes
    # GH nodes on a uniform whose quantile is constant -- that was a 7x row waste on every dose-rule /
    # doseBands / stratified unit.
    pt   <- vapply(nms, function(n) isTRUE(cov_dist[[n]][[".point"]]),
                   logical(1))
    ex   <- (disc & nms %in% (cov_dist[["discExact"]] %||% character(0))) | pt
    if (any(disc & !ex)) {
      # THE POOL IS A LAST RESORT, AND IT IS NOT JUST SLOWER -- IT IS SHARED. An equal-weight pool is a
      # deterministic function of `cov_dist`, so datagen() and the fit draw the SAME rows: any idiosyncrasy of
      # that one finite ensemble is generated into (E, V) and read back out as if it were population structure
      # (measured: 18.3 units of manufactured curvature in a coefficient that is not identified at all).
      npool <- max(as.integer(n_nodes)^d, 4096L)
      X <- .admCovRowsFor(cov_dist, npool, 0L)[, nms, drop = FALSE]
      # no latent normal score exists for a discrete pool, and none is wanted: a discrete covariate can never
      # make Delta normal.
      return(list(X = X, W = rep(1 / nrow(X), nrow(X)), z = NULL))
    }
    if (any(ex)) {
      # Cross the joint grid over the remaining margins with an EXACT enumeration of the separable discrete
      # ones. A pass-through column is monotone in its own uniform, so feeding the MIDPOINT of a level's
      # probability interval selects exactly that level -- verified below rather than assumed, since
      # `discExact` is a claim about a closure.
      iE <- which(ex); iJ <- which(!ex)
      .dz <- .admCovDiscCells(cov_dist, nms[iE])    # levels + probs, shared
      lv <- .dz$lv; pr <- .dz$pr
      lg <- as.matrix(expand.grid(lapply(lv, seq_along), KEEP.OUT.ATTRS = FALSE))
      wE <- Reduce(`*`, lapply(seq_along(iE), function(k) pr[[k]][lg[, k]]))
      uE <- vapply(seq_along(iE), function(k) {
        cp <- cumsum(pr[[k]]); (cp - pr[[k]] / 2)[lg[, k]] }, numeric(nrow(lg)))
      uE <- matrix(uE, nrow(lg), length(iE))
      if (length(iJ)) {
        .ng <- .adghNodeGrid(n_nodes, length(iJ))
        zJ  <- .ng$X; wJ <- .ng$W / sum(.ng$W)
      } else { zJ <- matrix(0, 1L, 0L); wJ <- 1 }
      nJ <- nrow(zJ); nE <- nrow(lg)
      u  <- matrix(0, nJ * nE, d, dimnames = list(NULL, nms))
      rj <- rep(seq_len(nJ), times = nE)      # joint block fastest
      re <- rep(seq_len(nE), each  = nJ)
      if (length(iJ))
        u[, iJ] <- .admCovU(zJ[rj, , drop = FALSE])
      u[, iE] <- uE[re, , drop = FALSE]
      X <- .admCovJointEval(jf, u, nms)
      want <- vapply(seq_along(iE), function(k) lv[[k]][lg[re, k]],
                     numeric(nrow(u)))
      if (!isTRUE(all.equal(unname(X[, iE, drop = FALSE]),
                            unname(matrix(want, nrow(u), length(iE))))))
        stop("admixr2: cov_dist$discExact names ",
             paste(sQuote(nms[iE]), collapse = ", "), ", but the sampler does ",
             "not map ", if (length(iE) == 1L) "it" else "them",
             " from the matching input uniform, so the enumerated levels are ",
             "not the ones it returns. Drop `discExact`.", call. = FALSE)
      if (!all(is.finite(X)))
        stop("admixr2: cov_dist$joint returned non-finite covariate values on ",
             "the quadrature grid.", call. = FALSE)
      # z is the latent score behind the CONTINUOUS block only; a discrete covariate has none, and can never
      # make Delta normal.
      return(list(X = X, W = as.numeric(wJ[rj] * wE[re]), z = NULL))
    }
    .ng <- .adghNodeGrid(n_nodes, d)
    z   <- .ng$X
    W   <- .ng$W
    u  <- stats::pnorm(z)
    u  <- pmin(pmax(u, .Machine$double.eps), 1 - .Machine$double.eps)
    colnames(u) <- nms
    X <- .admCovJointEval(jf, u, nms)
    if (!all(is.finite(X))) {
      # Almost always saturation, not a broken sampler: the grid's extreme nodes reach |z| ~ 6.4 at 15 nodes,
      # and pnorm() of a copula-scaled result rounds to exactly 1, after which qlnorm(1) is Inf.
      nb <- which(!is.finite(rowSums(X)))
      stop("admixr2: cov_dist$joint returned non-finite covariate values at ",
           length(nb), " of ", nrow(X), " quadrature nodes (first at u = ",
           paste(sprintf("%.3e", u[nb[1L], ]), collapse = ", "), ").\n",
           "  The grid's tail nodes are more extreme than a per-subject ",
           "sample, and a copula amplifies them further, so a sampler that ",
           "does `qnorm(u)` then `pnorm(...)` can saturate at exactly 0 or 1 ",
           "and return +/-Inf from its quantile function.\n",
           "  Clamp inside the sampler AFTER the pnorm step, e.g.\n",
           "    v <- pmin(pmax(pnorm(z), 1e-12), 1 - 1e-12)\n",
           "  or declare the dependence with `cor` and let admixr2 build the ",
           "sampler, or lower `cov_nodes`.", call. = FALSE)
    }
    return(list(X = X, W = W / sum(W), z = z))
  }
  one <- lapply(nms, function(n) .admCovNodesFor(cov_dist[[n]], n_nodes))
  X   <- as.matrix(expand.grid(lapply(one, `[[`, "x"), KEEP.OUT.ATTRS = FALSE))
  W   <- Reduce(`*`, lapply(seq_along(one), function(k)
           rep(rep(one[[k]]$w, each = prod(vapply(one[seq_len(k - 1L)],
                 function(o) length(o$x), integer(1)))),
               length.out = nrow(X))))
  colnames(X) <- nms
  # The latent normal scores behind X, assembled with the SAME stride -- what certifies Delta's law (see
  # .admShiftAffineResid). A margin given by `values` is discrete and has no score, but does not void the
  # others: expanded over EVERY margin so the stride matches X row for row, then narrowed to the continuous
  # columns (expanding only the kept margins would give a z with fewer rows than X).
  keep <- !vapply(nms, function(n) !is.null(cov_dist[[n]][["values"]]),
                  logical(1))
  z <- if (!any(keep)) NULL else {
    ixz <- as.matrix(expand.grid(lapply(one, function(o) seq_along(o$x)),
                                 KEEP.OUT.ATTRS = FALSE))
    do.call(cbind, lapply(which(keep), function(k)
      .adghNodes1(length(one[[k]]$x))$x[ixz[, k]]))
  }
  list(X = X, W = W / sum(W), z = z)
}

# Shift path -- the covariate dimension leaves the solver entirely
#
# When the covariates influence the model ONLY through a mu-referenced argument they act as a pure shift of
# that argument's random effect:
#
#     f(a, eta) == f(a_ref, eta + Delta(a))
#
# so the (a, eta) integral collapses onto an integral over u = Delta(a) + eta. The covariate never reaches the
# solver: it is held at its reference and the affected eta column carries its whole contribution, costing
# n_u * (nodes for the OTHER etas) rows instead of n_node^n_eta * n_cov^p -- CONSTANT in the number of covariates.

# Two properties make this cheap as well as exact: Delta is a function of the structural thetas and the
# covariates only -- no ODE, no eta, no time -- so it's evaluated by running the model's own parameter
# assignment in R over the covariate nodes as VECTORS (zero solves); and u's law is the mixture
# sum_j w_j N(Delta_j, omega^2), whose mean and variance are known exactly, so its quantiles come from Newton
# starting at a moment-matched normal rather than a grid or bracketing solve.

# THE PRECONDITION IS CHECKED NUMERICALLY, NEVER READ OFF THE MODEL TEXT. .admShiftVerify() evaluates the
# identity above against the compiled model at several etas and covariate values; the path is granted only if
# it holds to tolerance.

# Which assignment carries the covariates, and which eta shares it? Returns NULL unless EXACTLY one eta appears
# with them -- m > 1 (a covariate on two mu-referenced parameters) is representable but needs a vector u, which
# this path does not build.
.admShiftSpec <- function(ui, cov_names, eta_names) {
  lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (is.null(lst) || !length(cov_names)) return(NULL)
  # a covariate inside an if() is invisible to the scan below -- see .admCovInBranch()
  if (.admCovInBranch(lst, cov_names)) return(NULL)
  hit <- list()
  for (e in lst) {
    if (!is.call(e) || length(e) < 3L) next
    if (!as.character(e[[1L]])[1L] %in% c("<-", "=")) next
    v <- all.vars(e[[3L]])
    if (!any(cov_names %in% v)) next
    et <- intersect(eta_names, v)
    # an assignment carrying a covariate but NO random effect has nothing to shift; two random effects in one
    # assignment cannot be separated either
    if (length(et) != 1L) return(NULL)
    hit[[length(hit) + 1L]] <- list(param = as.character(e[[2L]])[1L],
                                    eta = et, rhs = e[[3L]])
  }
  if (!length(hit)) return(NULL)
  # More than one assignment may carry covariates -- a weight term on both CL and V, say -- so m = the number
  # of DISTINCT affected random effects; two assignments sharing one eta cannot.
  ets <- vapply(hit, `[[`, "", "eta")
  if (anyDuplicated(ets)) return(NULL)
  # The link of the mu-referenced argument, so Delta can be measured on the scale eta lives on; `exp` is the
  # pharmacometric default that the numerical verification will reject if wrong.
  ce <- tryCatch(ui$muRefCurEval, error = function(e) NULL)
  md <- tryCatch(ui$muRefDataFrame, error = function(e) NULL)
  lks <- vapply(ets, function(et) {
    lk <- ""
    if (!is.null(ce) && !is.null(md) && NROW(md)) {
      th <- md$theta[md$eta == et]
      if (length(th) && th[1L] %in% ce$parameter)
        lk <- as.character(ce$curEval[ce$parameter == th[1L]])[1L]
    }
    if (!is.null(lk) && nzchar(lk)) lk else "exp" }, "")
  list(eta = ets, link = unname(lks),
       param = vapply(hit, `[[`, "", "param"),
       rhs = lapply(hit, `[[`, "rhs"))
}

# Delta at a matrix of covariate values, relative to `aref`. ONE vectorised evaluation of the model's own
# assignment -- the node set goes through as columns, not row by row.
.admShiftDelta <- function(spec, struct, X, aref) {
  m  <- length(spec$eta)
  # The rxode2 namespace is the EVAL PARENT here, not a source of named internals -- `spec$rhs` is the user's own
  # model expression and rxode2 is the scope it was written against, so expit/logit/probit and anything else the
  # assignment names resolve the way they do in the model. Narrowing this to an explicit list of exports would
  # silently move any model naming something outside that list onto the product grid.
  ev <- new.env(parent = asNamespace("rxode2"))
  for (k in names(struct)) assign(k, struct[[k]], ev)
  for (e in spec$eta) assign(e, 0, ev)
  out <- matrix(0, nrow(X), m, dimnames = list(NULL, spec$eta))
  for (k in seq_len(m)) {
    inv <- switch(spec$link[k],
                  exp = , log = log,
                  expit = , logit = rxode2::logit,
                  probitInv = , probit = rxode2::probit,
                  identity)
    for (j in names(aref)) assign(j, aref[[j]], ev)
    p0 <- eval(spec$rhs[[k]], ev)
    # as.list() on a matrix row drops dimnames, so assign COLUMNS by name -- anything else silently leaves
    # every node at the reference and Delta is identically zero, which is finite, plausible and wrong.
    for (j in colnames(X)) assign(j, as.numeric(X[, j]), ev)
    d <- inv(eval(spec$rhs[[k]], ev)) - inv(p0)
    if (length(d) != nrow(X) || !all(is.finite(d))) return(NULL)
    out[, k] <- as.numeric(d)
  }
  out
}

# Quantiles of u = Delta + eta at Gauss-Hermite probabilities.
#
# u's law is the mixture sum_j W_j N(Delta_j, om^2). Its mean and variance are exact, so Newton starts from the
# moment-matched normal and converges in a few steps.
#
# Is the weighted law of Delta itself NORMAL? When it is, u = Delta(a) + eta is normal too, with variance
# Var(Delta) + omega^2, and its quantiles are the closed form the Newton inversion below merely converges to
# -- the retired "collapse" path, recovered as a special case of the shift. The test is on (Delta, W) ALONE,
# since the property that matters is "Delta(a) is normal", not "the covariate is normal".

# Standardised central moments 3..6 against N(0,1): a qualifying Delta scores ~1e-13 and a non-qualifying one
# ~1e0 -- thirteen orders, so the threshold is not a tuned quantity.
.ADM_SHIFT_GAUSS_TOL <- 1e-8

# Smolyak level for the joint design's VERIFICATION reference, where the full
# product rule is too big.
#
# A REFERENCE MUST BE BETTER THAN WHAT IT JUDGES. Measured on a model where
# log cl is exactly normal (closed-form E[cl^2]): Sobol's rel err on m2
# (6.4e-3) is ABOVE the 5e-3 tolerance -- a false refusal. Level 4 clears the
# tolerance by only ~10x on 201 points; level 5 clears it by ~400x on 681
# points, and level 6 does not build. The design being judged is still ~9
# orders better than the level-5 reference, so the check just can no longer
# refuse a design that is right.
.ADM_JOINT_VER_LEVEL <- 5L
.admShiftGaussResid <- function(D, W) {
  W  <- W / sum(W)
  m  <- sum(W * D)
  s2 <- sum(W * (D - m)^2)
  # A CONSTANT Delta (no covariate spread) is degenerate-normal: u is then just eta and the closed form is
  # exact, so admit it rather than dividing by zero. A NON-FINITE one is not: scoring it 0 would route NaN
  # through the closed form and return a node set full of NaN wearing a valid shape.
  if (!is.finite(s2)) return(Inf)
  if (s2 <= 0) return(0)
  zz  <- (D - m) / sqrt(s2)
  mom <- vapply(3:6, function(k) sum(W * zz^k), numeric(1))
  max(abs(mom - c(0, 3, 0, 15)) / c(1, 3, 1, 15))
}

# Is Delta an AFFINE image of the latent normal scores?
#
# This is the certificate, and it replaces asking whether Delta's own moments look normal. admixr2 builds every
# continuous covariate as X = F^-1(Phi(z)) from a jointly normal z, so an affine Delta = c + B z is exactly
# normal, and jointly so across coordinates -- covering both cases worth having: a normal covariate entering
# linearly, and a LOGNORMAL one entering through log(). A moment test on Delta cannot do this job above one
# dimension (Cramer-Wold needs ALL projections). It is one-sided: a jointly normal Delta that is not affine in
# z is refused and takes the mixture route instead, which is correct but slower.
.admShiftAffineResid <- function(D, W, z) {
  if (is.null(z)) return(Inf)
  D <- as.matrix(D); z <- as.matrix(z)
  if (nrow(z) != nrow(D) || !all(is.finite(z)) || !all(is.finite(D)))
    return(Inf)
  Wn <- W / sum(W); sw <- sqrt(Wn)
  A  <- cbind(1, z) * sw
  q  <- tryCatch(qr(A), error = function(e) NULL)
  if (is.null(q) || q$rank < ncol(A)) return(Inf)
  r <- 0
  for (k in seq_len(ncol(D))) {
    m   <- sum(Wn * D[, k])
    sd0 <- sqrt(max(sum(Wn * (D[, k] - m)^2), 0))
    if (sd0 <= 0) next                  # constant column is affine trivially
    y   <- D[, k] * sw
    r   <- max(r, sqrt(sum((y - qr.fitted(q, y))^2)) / sd0)
  }
  r
}

# One predicate, so the objective and the gradient cannot key off different tests. `m` is the shift dimension:
# at m = 1 a moment test on Delta is a valid fallback when no latent score is to hand; above that only the
# affine certificate will do.
.admShiftGaussOK <- function(D, W, z, m) {
  if (!is.null(z) &&
      .admShiftAffineResid(D, W, z) < .ADM_SHIFT_GAUSS_TOL) return(TRUE)
  if (m > 1L) return(FALSE)
  D <- as.matrix(D)
  .admShiftGaussResid(D[, 1L], W) < .ADM_SHIFT_GAUSS_TOL
}

# Every structural theta by name -- ESTIMATED ones at their current value, fix()ed ones at the value in iniDf.
# Delta is evaluated in a plain R environment, so a fix()ed covariate coefficient that is absent from `struct`
# would be looked up in the search path instead of the model.
.admShiftStruct <- function(pinfo, struct = NULL) {
  out <- list()
  d <- pinfo$iniDf
  if (!is.null(d) && NROW(d)) {
    keep <- is.na(d$neta1) & (is.na(d$err) | d$err == "")
    out <- as.list(stats::setNames(as.numeric(d$est[keep]),
                                   as.character(d$name[keep])))
  }
  cur <- if (is.null(struct)) pinfo$struct_init else struct
  for (k in names(cur)) out[[k]] <- unname(cur[[k]])
  out
}

# The reference covariate values the shift is measured against: each covariate's own mean, which is where the
# study is solved.
.admShiftRef <- function(cov_dist, cov_names) {
  r <- lapply(cov_names, function(n) .admCovMeanOf(cov_dist[[n]]))
  names(r) <- cov_names
  if (any(vapply(r, function(z) is.null(z) || !is.finite(z), logical(1))))
    return(NULL)
  r
}

# Covariate spec moments, and the identifiability warning

# Which parameter assignment does a covariate enter, and which eta shares it?
#
# The ONLY consumer is .admWarnCovIdentifiability(), which needs to know whether a covariate sits on the flat
# (theta, omega, beta) ridge -- a question about whether a warning applies, so a syntactic answer is adequate.
# It is NOT adequate for ROUTING, and must never be used for it again -- .admShiftSpec() + .admShiftVerify()
# are the routing pair, answered against the compiled model.
.admCovParamEta <- function(ui, cov, eta_names) {
  lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (is.null(lst)) return(NULL)
  asg <- Filter(function(e)
    is.call(e) && length(e) >= 3L &&
      as.character(e[[1L]])[1L] %in% c("<-", "="), lst)
  reads <- vapply(asg, function(e) cov %in% all.vars(e[[3L]]), logical(1))
  # The ridge argument requires the model to see the covariate ONLY through the mu-referenced sum: that is what
  # makes the prediction a function of `gamma*a + omega*b` rather than of `(a, b)` separately. A covariate read
  # by a SECOND assignment restores the separate dependence and is identified from one population, so there is
  # no ridge and no warning to give.
  if (sum(reads) != 1L) return(NULL)
  e  <- asg[[which(reads)]]
  et <- intersect(eta_names, all.vars(e[[3L]]))
  if (length(et) != 1L) return(NULL)
  list(param = as.character(e[[2L]])[1L], eta = et)
}

# The covariate value the model is SOLVED at when the study does not name one.

# The shift path measures Delta(a) relative to it (.admShiftRef), and any study mixing a fixed `cov` with a
# distributed one needs a value for the fixed part. Deriving it from `cov_dist` rather than making the user
# restate it removes a way for the two to disagree silently.
# A covariate's OWN distribution inside `cd`. A conditioned child (a stratum,
# a dose-function node, a correlated dose band) keeps its DECLARED margins plus
# latentMu/latentScale, because the collapse needs them in that form; a reader
# wanting the covariate's mean, spread or quantiles must fold them back in, or
# every child reads as the unconditional margin and the between-study contrast
# disappears.
.admCovEffMargin <- function(cd, cv) {
  sp <- cd[[cv]]
  if (!is.list(sp) || !is.null(sp[["values"]]) || isTRUE(sp[[".point"]]))
    return(sp)
  j <- match(cv, .admCovSpecNames(cd))
  if (is.na(j)) return(sp)
  m <- cd[["latentMu"]][j] %||% 0; v <- cd[["latentScale"]][j] %||% 1
  if (m == 0 && v == 1) return(sp)
  list(quantile = function(u)
    .admCovQuantile(sp, stats::pnorm(m + v * stats::qnorm(u))))
}

.admCovMeanOf <- function(spec) {
  if (!is.null(spec$values)) {
    pr <- spec$probs %||% rep(1, length(spec$values))
    return(sum(as.numeric(spec$values) * pr) / sum(pr))
  }
  if (is.function(spec$quantile))
    return(mean(spec$quantile((seq_len(1024L) - 0.5) / 1024L)))
  if (!is.null(spec$meanlog)) return(exp(spec$meanlog + spec$sdlog^2 / 2))
  spec$mu
}

# Spread of a covariate spec, on the scale the identifiability ridge lives on.
.admCovSdOf <- function(spec) {
  if (!is.null(spec$values)) {
    pr <- spec$probs %||% rep(1, length(spec$values)); pr <- pr / sum(pr)
    m <- sum(as.numeric(spec$values) * pr)
    return(sqrt(sum(pr * (as.numeric(spec$values) - m)^2)))
  }
  if (is.function(spec$quantile)) {
    # POPULATION sd of the 1024 midpoints, not stats::sd() -- these are quadrature nodes for E_a[.], not a
    # sample, and the `values` branch above already uses the population form.
    q <- spec$quantile((seq_len(1024L) - 0.5) / 1024L)
    return(sqrt(mean((q - mean(q))^2)))
  }
  if (!is.null(spec$meanlog)) return(spec$sdlog)
  spec$sd
}

# Warn when a covariate coefficient cannot be identified from the data supplied.
#
# When a covariate shares a mu-referenced argument with a random effect, the model sees only u = Delta(a) +
# eta, so ONE population determines just two quantities -- u's mean and variance -- against three parameters.
# The likelihood is then EXACTLY flat along
#
#     theta'   = theta + (b - b')*mu_a
#     omega'^2 = omega^2 + (b^2 - b'^2)*sd_a^2
#
# (verified: the objective is bit-identical across b from 0.40 to 1.10). Only BETWEEN-STUDY variation in the
# covariate distribution breaks it. A covariate on a parameter with NO random effect is not affected.
.admWarnCovIdentifiability <- function(.ui, pinfo, studies) {
  # CANONICALISE FIRST: this is the one entry point that reads the RAW study list, before the user's shorthand
  # is expanded. `mean`/`sd` has no branch in .admCovMeanOf, so an un-canonicalised spec made between-study
  # variation invisible and fired the "not identifiable" warning on exactly the contrast that identifies it.
  studies <- .admCovAsList(lapply(studies, function(s) {
    if (is.list(s) && !is.null(s[["cov_dist"]]))
      s[["cov_dist"]] <- tryCatch(.admCovDistCanon(s[["cov_dist"]]),
                                  error = function(e) s[["cov_dist"]])
    s
  }))
  # A study declares a covariate one of two ways: as the distribution it is marginalised over (`cov_dist`), or
  # as the value it is conditioned at (`cov`) -- these are the same object at two resolutions, and BOTH break
  # the ridge. Reading `cov_dist` alone warned that a source reporting by stratum was unidentified.
  .decl <- function(s, cv) {
    d <- .admCovEffMargin(s[["cov_dist"]], cv)
    if (!is.null(d))
      return(c(.admCovMeanOf(d) %||% NA_real_, .admCovSdOf(d) %||% NA_real_))
    v <- .admCovOne(s, cv)
    if (!is.null(v) && is.numeric(v) && length(v) == 1L && is.finite(v))
      return(c(as.numeric(v), 0))
    NULL
  }
  cvs <- unique(unlist(lapply(studies, function(s)
    c(.admCovSpecNames(s[["cov_dist"]]), names(s[["cov"]])))))
  for (cv in cvs) {
    # only covariates that share an argument with an eta sit on the ridge
    if (is.null(.admCovParamEta(.ui, cv, pinfo$eta_col_names))) next
    sp <- Filter(Negate(is.null), lapply(studies, .decl, cv = cv))
    if (length(sp) == 0L) next
    mu <- vapply(sp, `[`, numeric(1), 1L)
    sd <- vapply(sp, `[`, numeric(1), 2L)
    varies <- (length(unique(signif(mu, 10))) > 1L) ||
              (length(unique(signif(sd, 10))) > 1L)
    # THE RIDGE IS FLAT ONLY WHERE u = Delta(a) + eta IS NORMAL, which by Cramer is exactly where Delta is --
    # the same certificate the shift path routes on. Then u's law is pinned by (beta + gamma mu_a, gamma^2
    # sigma_a^2 + omega^2) and any (gamma, omega) holding that pair fixed predicts identically. For a covariate
    # that does NOT certify, u is a MIXTURE, whose law is not determined by its first two moments, so the
    # aggregate V separates the pair and the coefficient is identified from ONE pooled source. Measured along
    # the ridge, -2LL moving from its centre: normal 0.000000 (exactly flat); binary {0,1} 4.9/3.5/80.1;
    # 4-level discrete 2.0/1.4/19.8; lognormal raw 167/63/115 -- sex, formulation and genotype are all in that
    # group and all routinely reported as one pooled summary, so this was not a corner case.
    if (!varies && !isTRUE(.admCovRidgeFlat(.ui, pinfo, studies, cv)))
      varies <- TRUE
    if (!varies)
      warning("admixr2: the coefficient on covariate '", cv, "' is not ",
              "identifiable from these data. It enters the same argument as a ",
              "random effect, and every study declaring it has the SAME ",
              "covariate distribution, so the likelihood is exactly flat along ",
              "a trade-off between that coefficient, the corresponding fixed ",
              "effect and omega. Identification needs sources whose covariate ",
              "MEANS or SPREADS differ, or one source reporting its summary ",
              "metrics BY covariate stratum.", call. = FALSE)
  }
  invisible(NULL)
}

#' Draw covariate values from a `cov_dist` specification
#'
#' Simulates the covariate values admixr2 itself would use for `n` subjects,
#' from the same specification a study carries in `cov_dist`. It is the way to
#' see what a specification actually describes --- to check that a reported mean
#' and standard deviation were transcribed correctly, that a correlation points
#' the way round you meant, or that a copula sampler returns what you think it
#' does --- before a fit depends on it.
#'
#' @param cov_dist A covariate specification, as given to a study. Each element
#'   names a covariate and describes its distribution, either as `mean` and `sd`
#'   on the covariate's own scale --- NORMAL by default, so pass
#'   `dist = "lnorm"` for the positive margin an allometric term needs (only
#'   `covDist()` defaults to lognormal) --- or as a `quantile` function,
#'   or as `values` (with optional
#'   `probs`) for a discrete covariate. A `cor` entry --- a scalar for two
#'   covariates, or a correlation matrix --- links them through a Gaussian
#'   copula. A `joint` function takes the matrix of uniforms and returns one
#'   column per covariate, which is how an arbitrary copula, an R-vine included,
#'   is supplied.
#' @param n Number of subjects to draw.
#' @param n_eta Number of random effects in the model the specification belongs
#'   to. The draws are deterministic and come from Sobol dimensions after the
#'   random effects', so passing the model's own `n_eta` reproduces exactly the
#'   values a fit would use. The default of `0` is right for inspecting a
#'   specification on its own.
#'
#' @return A numeric matrix with `n` rows and one named column per covariate.
#'
#' @examples
#' # a baseline-characteristics table, transcribed directly
#' X <- covDraw(list(WT   = list(mean = 72, sd = 16),
#'                   CRCL = list(mean = 90, sd = 25),
#'                   cor  = 0.6), n = 500)
#' colMeans(X)
#' stats::cor(log(X[, "WT"]), log(X[, "CRCL"]))
#' @export
covDraw <- function(cov_dist, n = 1000L, n_eta = 0L) {
  if (!is.list(cov_dist) || !length(cov_dist))
    stop("admixr2: `cov_dist` must be a non-empty list naming each covariate.",
         call. = FALSE)
  .admCovRowsFor(cov_dist, as.integer(n), as.integer(n_eta))
}

# covDist() -- the user-facing constructor
#
# What a user HAS is a baseline-characteristics table: a covariate name, a mean and an SD per row, sometimes a
# correlation. What the internals consume is a nested list of canonical specs. covDist() is the bridge, crossed
# ONCE at construction, where an error can name the covariate rather than at the first objective evaluation.
#
# A NAMED numeric vector is required for the two-number forms, deliberately: `WT = c(72, 16)` would be terser,
# but `SEX = c(0, 1)` is then ambiguous between "mean 0, sd 1" and "the levels 0 and 1".
#
# Convert a baseline-table entry into a covDist margin -- papers report a covariate in whichever way suited the
# journal, so accept the forms that actually appear rather than one canonical pair.
.admPopSpec <- function(v, nm, dist) {
  bad <- function(...) stop("admixr2: covariate '", nm, "': ", ..., call. = FALSE)
  if (is.list(v) && (!is.null(v$quantile) || !is.null(v$values))) return(v)
  v <- unlist(v)
  g <- function(k) if (k %in% names(v)) unname(v[[k]]) else NULL
  # `c(median = 92, iqr = c(62, 118))` flattens to names median, iqr1, iqr2 -- c() renames the elements of a
  # vector argument -- so a two-value entry has to be collected by PREFIX, not by exact name.
  gg <- function(k) { i <- grepl(paste0("^", k, "[0-9]*$"), names(v))
                      if (any(i)) unname(v[i]) else NULL }
  # a proportion: `SEX = c(male = 0.55)` is how a baseline table prints it
  .known <- c("mean", "median", "sd", "cv", "meanlog", "sdlog")
  if (length(v) == 1L && !is.null(names(v)) && !names(v) %in% .known &&
      !grepl("^(iqr|range)[0-9]*$", names(v))) {
    p <- unname(v[[1L]])
    if (!is.finite(p) || p < 0 || p > 1)
      bad("'", names(v), " = ", p, "' must be a proportion between 0 and 1.")
    return(list(values = c(0, 1), probs = c(1 - p, p), .level = names(v)))
  }
  if (!is.null(g("meanlog")) && !is.null(g("sdlog")))
    return(list(meanlog = g("meanlog"), sdlog = g("sdlog")))
  ctr <- g("mean") %||% g("median")
  if (is.null(ctr)) bad("needs a `mean` or a `median` (or `meanlog`/`sdlog`).")
  if (!is.finite(ctr)) bad("has a non-finite centre.")
  if (identical(dist, "lnorm") && ctr <= 0)
    bad("has centre ", ctr, ", which a lognormal margin cannot represent. Use ",
        '`dist = "normal"`.')
  # A lognormal's median is exp(meanlog) and its mean sits exp(s2 / 2) above that,
  # so which of the two was reported changes meanlog.
  is_med <- is.null(g("mean"))
  # spread, in whichever currency the paper used
  sd <- g("sd")
  if (is.null(sd) && !is.null(g("cv"))) {
    if (is.finite(g("cv")) && g("cv") < 1)
      warning("admixr2: covariate '", nm, "': `cv` is a percent, so ", g("cv"),
              " means ", g("cv"), "%. If the paper reports a fraction, give ",
              "cv = ", 100 * g("cv"), ".", call. = FALSE)
    sd <- ctr * g("cv") / 100
  }
  if (is.null(sd) && !is.null(gg("iqr"))) {
    q <- gg("iqr")
    if (length(q) != 2L) bad("`iqr` needs two values, e.g. iqr = c(62, 88).")
    # exact for the assumed shape rather than a rule of thumb: on the scale the margin is modelled on, IQR =
    # 1.349 sd
    q <- sort(q)
    med <- g("median")
    if (!is.null(med) && (med < q[1L] || med > q[2L]))
      bad("has median ", signif(med, 4), " outside its own iqr c(",
          signif(q[1L], 4), ", ", signif(q[2L], 4), ").")
    # A REPORTED (median, IQR) NEED NOT BE CONSISTENT with the assumed shape, and usually is not: real quartiles
    # are rarely symmetric about the median on any scale. Only two of the three numbers can be honoured, so
    # honour the median (the headline) and the IQR WIDTH (the spread), and say when the third disagrees.
    lbl <- if (is_med) "median" else "mean"
    .chk <- function(mid, tol, what, want = ctr) {
      if (abs(mid - want) > tol * abs(want))
        message("admixr2: covariate '", nm, "': ", lbl, " ", signif(ctr, 4),
                " and iqr c(", signif(q[1L], 4), ", ", signif(q[2L], 4),
                ") are not consistent with a ", what, " margin -- the ",
                "quartiles centre on ", signif(mid, 4), " instead. Matching ",
                "the ", lbl, " and the IQR WIDTH; the quartiles will come out ",
                "shifted. Give `sd =` if the paper reports one.")
    }
    if (identical(dist, "lnorm")) {
      if (q[1L] <= 0) bad("has an `iqr` a lognormal margin cannot represent; ",
                          'use `dist = "normal"`.')
      sl <- diff(log(q)) / 1.34898
      ml <- if (is_med) log(ctr) else log(ctr) - sl^2 / 2
      .chk(sqrt(q[1L] * q[2L]), 0.02, "lognormal", exp(ml))
      return(list(meanlog = ml, sdlog = sl))
    }
    .chk(mean(q), 0.02, "normal")
    sd <- diff(q) / 1.34898
  }
  if (is.null(sd) && !is.null(gg("range"))) {
    r <- gg("range")
    if (length(r) != 2L) bad("`range` needs two values, e.g. range = c(35, 160).")
    # A MIN-MAX IS NOT A SPREAD, and the conversion is a rule of thumb whose error grows with n -- said out loud
    # rather than folded in silently, because the covariate spread is what a covariate coefficient is estimated
    # from and getting it wrong is not visible in any diagnostic.
    message("admixr2: covariate '", nm, "': deriving the spread from a min-max ",
            "via range/4, which is a rule of thumb, not an identity -- it is ",
            "reasonable near n = 30 and too WIDE for a large study. Prefer ",
            "`iqr = c(lo, hi)` or `sd =` when the paper gives one.")
    sd <- diff(sort(r)) / 4
  }
  if (is.null(sd))
    bad("needs a spread: `sd`, `cv` (as a percent), `iqr = c(lo, hi)` or ",
        "`range = c(min, max)`.")
  if (!is.finite(sd) || sd <= 0) bad("needs a finite POSITIVE spread.")
  if (identical(dist, "lnorm")) {
    # match the reported centre and sd on the natural scale exactly. With a median
    # sd^2 = m^2 t (t - 1) for t = exp(s2); a cv does not depend on the centre.
    r <- sd / ctr
    if (!is_med) {
      s2 <- log1p(r^2)
      return(list(meanlog = log(ctr) - s2 / 2, sdlog = sqrt(s2)))
    }
    s2 <- if (is.null(g("sd")) && !is.null(g("cv"))) log1p(r^2)
          else log((1 + sqrt(1 + 4 * r^2)) / 2)
    list(meanlog = log(ctr), sdlog = sqrt(s2))
  } else list(mu = ctr, sd = sd)
}

# `dist` goes LAST, and it is the covDist() argument -- NOT hard-coded "norm": the delegation below converts
# median/iqr, mean/cv and mean/range straight to mu/sd, so covDist(dist = "lnorm") was silently discarded for
# every vocabulary except c(mean=, sd=).
.admCovSpecFromVec <- function(v, nm, dist = "normal") {
  bad <- function(...) stop("admixr2: covariate ", sQuote(nm), " ", ...,
                            call. = FALSE)
  if (is.list(v) || is.function(v)) return(v)
  if (!is.numeric(v)) bad("must be numeric.")
  k <- names(v)
  if (is.null(k) || any(!nzchar(k)))
    bad("needs NAMED values, e.g. c(mean = 72, sd = 16), c(mu = , sd = ) or ",
        "c(meanlog = , sdlog = ). An unnamed pair is ambiguous: c(0, 1) could ",
        "be a mean and an SD, or the two levels of a binary covariate.")
  k <- tolower(k)
  has <- function(...) all(c(...) %in% k)
  g <- function(x) as.numeric(v[[which(k == x)[1L]]])
  if (has("mean", "sd"))       return(list(mean = g("mean"), sd = g("sd")))
  if (has("mu", "sd"))         return(list(mu = g("mu"), sd = g("sd")))
  if (has("meanlog", "sdlog")) return(list(meanlog = g("meanlog"),
                                           sdlog = g("sdlog")))
  # CONTINUOUS-SUMMARY VOCABULARY IS NOT A SET OF LEVELS: `c(median = 92, iqr = c(62, 118))` and
  # `c(mean = 72, cv = 22)` both fell through to the categorical branch below with no error. Delegate to the
  # same parser admPopulation() uses rather than teach two vocabularies.
  if (any(k %in% c("mean", "median", "sd", "cv", "meanlog", "sdlog")) ||
      any(grepl("^(iqr|range)[0-9]*$", k))) {
    sp <- .admPopSpec(stats::setNames(as.numeric(v), k), nm,
                      if (identical(dist, "lnorm")) "lnorm" else "norm")
    # [[ ]], NOT $. .admPopSpec returns meanlog/sdlog on the lnorm branch, and BOTH `$mean` and `$sd`
    # PARTIAL-MATCH those -- so this line silently reinterpreted a lognormal's log-scale parameters as a
    # normal's natural ones, putting every quadrature node at 4.25 kg instead of near 72. .admPopSpec never
    # returns `mean`, so with [[ ]] this is the no-op it was always meant to be.
    if (!is.null(sp[["mean"]])) sp <- list(mu = sp[["mean"]], sd = sp[["sd"]])
    return(sp)
  }
  # anything else named is read as a CATEGORICAL covariate: the names are the levels' labels and the values
  # their proportions, which is how a baseline table reports sex, a genotype or a dosing band
  if (any(v < 0)) bad("has negative probabilities, reading it as categorical.")
  if (!sum(v) > 0) bad("has probabilities summing to zero.")
  # A SINGLE named proportion is a BINARY covariate, not a one-level one. `SEX = c(male = 0.55)` is exactly how
  # a baseline table prints it, but normalising it like a level vector divides 0.55 by itself, giving one level
  # at probability 1, i.e. a CONSTANT whose coefficient is not identified.
  #
  # A SINGLE value is only a proportion if it IS one: `c(kg = 70)` is not, and reading it as one gives
  # P(absent) = -69. Refuse it and name both spellings.
  if (length(v) == 1L) {
    p1 <- as.numeric(v)
    if (!is.finite(p1) || p1 < 0 || p1 > 1)
      bad("is a single value ", format(p1), ", which is read as the ",
          "proportion in level ", sQuote(names(v)), " and so must lie in ",
          "[0, 1]. For a continuous covariate give two numbers, e.g. ",
          "c(mean = ", format(p1), ", sd = ...); for a fixed value use the ",
          "study's `cov`, not `cov_dist`.")
    return(list(values = c(0, 1), probs = c(1 - p1, p1), labels = names(v)))
  }
  # Values may be counts, so a range cannot be told from levels by size: only its
  # names give it away. Normalising c(min = 50, max = 110) made a binary covariate.
  # Not "low"/"high": those are real level labels for a dosing band. "lo"/"hi" can
  # be too, so they only count when the values cannot be proportions.
  if (any(k %in% c("min", "max", "minimum", "maximum", "lower", "upper", "q1", "q3")) ||
      (any(k %in% c("lo", "hi")) && any(v > 1)))
    bad("looks like a range, not a set of levels. Give it with a centre, e.g. ",
        "c(median = , range = c(min, max)).")
  # Proportions from a rounded table sum to about 1, percentages to about 100.
  # Further off usually means a dropped level, and normalising then shifts every
  # level that remains. Counts that happen to total near 100 warn too.
  s <- sum(v)
  tgt <- if (all(v < 1)) 1 else if (s >= 90 && s <= 110) 100 else NA
  if (!is.na(tgt) && abs(s - tgt) > 0.02 * tgt)
    warning("admixr2: covariate '", nm, "': values sum to ", format(s, digits = 3),
            ", not ", tgt, ", and were rescaled. Check for a level missing from ",
            "the table.", call. = FALSE)
  list(values = seq_along(v) - 1, probs = as.numeric(v) / sum(v),
       labels = names(v))
}

.admCovDistFromDf <- function(df) {
  low <- tolower(names(df))
  pick <- function(...) { i <- which(low %in% c(...))
    if (length(i)) i[1L] else NA_integer_ }
  inm <- pick("covariate", "cov", "name", "parameter")
  if (is.na(inm))
    stop("admixr2: a data.frame passed to covDist() needs a column naming the ",
         "covariate -- one of `covariate`, `cov`, `name` or `parameter`. Got: ",
         paste(names(df), collapse = ", "), ".", call. = FALSE)
  im <- pick("mean", "m"); isd <- pick("sd", "s", "stdev", "std")
  if (is.na(im) || is.na(isd))
    stop("admixr2: a data.frame passed to covDist() needs `mean` and `sd` ",
         "columns. Got: ", paste(names(df), collapse = ", "), ".", call. = FALSE)
  idst <- pick("dist", "distribution")
  stats::setNames(lapply(seq_len(nrow(df)), function(i) {
    sp <- list(mean = as.numeric(df[[im]][i]), sd = as.numeric(df[[isd]][i]))
    if (!is.na(idst)) sp$dist <- as.character(df[[idst]][i])
    sp
  }), as.character(df[[inm]]))
}

#' Describe the covariate distribution a study's subjects span
#'
#' Builds the `cov_dist` a study carries, from what a publication actually
#' reports: a mean and a standard deviation per covariate, and optionally a
#' correlation between them. Validation happens here, where an error can name
#' the covariate, rather than at the first objective evaluation of a fit.
#'
#' @param ... One argument per covariate, named as the model reads it. Each is
#'   one of:
#'   \describe{
#'     \item{`c(mean = , sd = )`}{Mean and SD on the covariate's own scale ---
#'       what a baseline table reports. Normal by default; `dist = "lnorm"`
#'       moment-matches a lognormal margin instead, which is what you want for
#'       a covariate that must stay positive (see `dist`).}
#'     \item{`c(mu = , sd = )` / `c(meanlog = , sdlog = )`}{A normal or
#'       lognormal margin given directly on its own scale.}
#'     \item{`c(label = prob, ...)`}{A categorical covariate: names are the
#'       level labels, values their proportions. Levels are coded `0, 1, ...`
#'       in the order given.}
#'     \item{a `list(...)`}{The canonical form, for anything else --- including
#'       `list(quantile = f)` for an arbitrary margin.}
#'   }
#'   Alternatively a single data.frame with `covariate`, `mean` and `sd`
#'   columns (and optionally `dist`): a baseline-characteristics table
#'   transcribed as-is.
#' @param cor Correlation between the covariates: a scalar for two of them, or
#'   a correlation matrix (named, in any order). Realised through a Gaussian
#'   copula on the declared margins.
#' @param joint **Not accepted yet, and an error if given.** It is the place an
#'   arbitrary sampler will attach --- a function receiving the matrix of
#'   uniforms admixr2 supplies and returning one named column per covariate, on
#'   each covariate's own scale, which is the shape a vine copula produces ---
#'   but the contract around it is not settled, so the argument refuses rather
#'   than half-works. Use `cor` for dependence: it builds a Gaussian copula
#'   over the declared margins.
#' @param dist Default margin for the `c(mean = , sd = )` form: `"normal"`
#'   (default) or `"lnorm"`. A per-covariate `dist` wins over it.
#'
#'   Choose `"lnorm"` when the model needs the covariate to stay positive. A
#'   normal margin is unbounded below and the quadrature reaches 3.75 standard
#'   deviations, so any covariate with a coefficient of variation above about
#'   0.27 (the guard is `mu - 3.75 * sd <= 0`) gets a node at or below zero,
#'   where an allometric or log term is `NaN`.
#'   `covDist()` warns when that would happen.
#'
#' @return A validated `cov_dist`, ready to pass to a study. Printing it shows
#'   each covariate's realised mean, SD and type.
#'
#' @section Covariates the model does not read:
#'   A distribution may name covariates the analysis model never uses. The
#'   prediction cannot depend on them, so integrating over them changes nothing
#'   and they are left off the design, with a message naming them. This is what
#'   lets a NESTED pair of models share one set of studies: the null model of a
#'   covariate test simply omits the term, while the population it was fitted to
#'   still describes everyone who was enrolled. Marginalising a covariate out of
#'   a correlated specification is exact --- every surviving margin keeps the
#'   distribution it was given.
#'
#'   A covariate the model *does* read must still be described, by a `cov_dist`
#'   entry or a fixed `cov` value, so a mistyped name is reported as the
#'   covariate it left undescribed rather than passing unnoticed.
#'
#' @examples
#' # what a baseline-characteristics table reports
#' cd <- covDist(WT = c(mean = 72, sd = 16), CRCL = c(mean = 90, sd = 25),
#'               cor = 0.6)
#' cd
#'
#' # a categorical covariate: labels are the levels, values their proportions
#' covDist(SEX = c(female = 0.55, male = 0.45))
#'
#' # or transcribe the table itself
#' covDist(data.frame(covariate = c("WT", "CRCL"),
#'                    mean = c(72, 90), sd = c(16, 25)))
#'
#' @seealso [covDraw()] to see what a specification describes,
#'   [covStrata()] to cut it into strata.
#' @export
covDist <- function(..., cor = NULL, joint = NULL,
                    dist = c("normal", "lnorm")) {
  dist <- match.arg(dist)
  # NOT ACCEPTED YET. The argument stays in the signature so the refusal can
  # name the alternative, and so switching it back on is this one guard. The
  # machinery below it is live and tested via with_opaque_joint(); what is not
  # settled is the contract, which is the vine-copula work.
  if (!is.null(joint))
    stop("admixr2: `joint` is not accepted yet. Dependence between covariates ",
         "goes through `cor` for now, e.g. covDist(WT = c(mean = 72, sd = 16), ",
         "CRCL = c(mean = 90, sd = 25), cor = c(WT.CRCL = 0.45)), which builds ",
         "a Gaussian copula over the declared margins. An arbitrary sampler ",
         "-- a vine copula among them -- is planned, not released.",
         call. = FALSE)
  a <- list(...)
  if (length(a) == 1L && is.null(names(a)) && is.data.frame(a[[1L]]))
    out <- .admCovDistFromDf(a[[1L]])
  else {
    if (!length(a) || is.null(names(a)) || any(!nzchar(names(a))))
      stop("admixr2: covDist() needs one NAMED argument per covariate, named ",
           "as the model reads it -- e.g. covDist(WT = c(mean = 72, sd = 16)).",
           call. = FALSE)
    out <- stats::setNames(
      lapply(seq_along(a), function(i)
        .admCovSpecFromVec(a[[i]], names(a)[i], dist)),
      names(a))
  }
  if (!length(out))
    stop("admixr2: covDist() needs at least one covariate.", call. = FALSE)
  if (is.null(names(out)) || anyNA(names(out)) || any(!nzchar(names(out))))
    stop("admixr2: covDist() needs a non-empty name for every covariate.",
         call. = FALSE)
  if (anyDuplicated(names(out)))
    stop("admixr2: covDist() has duplicate covariate name(s): ",
         paste(sQuote(unique(names(out)[duplicated(names(out))])),
               collapse = ", "), ".", call. = FALSE)
  # the default margin applies only where the covariate did not choose one, and only to the mean/sd shorthand
  # -- every other form already names its scale
  for (nm in names(out)) {
    sp <- out[[nm]]
    if (is.list(sp) && !is.null(sp[["mean"]]) && is.null(sp[["dist"]]))
      out[[nm]][["dist"]] <- dist
  }
  if (!is.null(cor))   out[["cor"]]   <- cor
  if (!is.null(joint)) out[["joint"]] <- joint
  # Canonicalise NOW, so an impossible moment match or a non-PD correlation is reported here, naming the
  # covariate, rather than surfacing from inside the first objective evaluation of a fit.
  # What each entry REPORTS -- a centre and a spread, as against the
  # distribution itself -- so a study's `range` can keep them; see
  # .admCovEnrol(). Read here because the canon rewrites `mean`/`sd`.
  # (a data frame is a baseline table by construction: every row is one)
  .rep <- if (length(a) == 1L && is.null(names(a)))
            lapply(out, function(sp) c(centre = "mean", spread = "sd"))
          else Filter(Negate(is.null), stats::setNames(
            lapply(a, .admPopReported), names(a)))
  out <- .admCovDistCanon(out)
  for (nm in .admCovSpecNames(out)) .admCovCheckSpec(out[[nm]], nm)
  # A NORMAL margin is unbounded below, and the quadrature reaches |z| = 5.19 at the default 7 nodes -- so any
  # covariate with a CV above about 0.27 gets a node at or below zero, and an allometric or log term evaluated
  # there is NaN (weight 72+/-16, CV 0.22, is a typical case). It is only a WARNING: a centred covariate --
  # a log-ratio, a z-score -- is legitimately negative and needs no fixing. Use .admCovSpecNames, not
  # names(out): the metadata siblings are a function (`joint`) and a matrix (`latentR`), and sp[["mu"]] on
  # either is an error, not a NULL.
  for (nm in .admCovSpecNames(out)) {
    sp <- out[[nm]]
    if (!is.list(sp) || is.null(sp[["mu"]]) || is.null(sp[["sd"]])) next
    if (sp[["mu"]] - 3.75 * sp[["sd"]] <= 0 && sp[["mu"]] > 0)
      warning("admixr2: covariate ", sQuote(nm), " has a NORMAL margin with ",
              "mean ", format(sp[["mu"]]), " and sd ", format(sp[["sd"]]),
              ", so the quadrature reaches ",
              format(round(sp[["mu"]] - 3.75 * sp[["sd"]], 2)),
              " -- at or below zero. If the model uses it in a power, ",
              "allometric or log term that is NaN, and you want ",
              'dist = "lnorm", which is positive by construction. Ignore this ',
              "if the covariate is genuinely centred.", call. = FALSE)
  }
  # Remember HOW dependence was declared. Canonicalisation turns `cor` into a joint sampler, so without this
  # the print method reports every correlated spec as an opaque sampler and hides the number the user actually
  # typed.
  structure(out, class = c("covDist", "list"),
            declared = if (!is.null(joint)) "joint sampler"
                       else if (is.null(cor)) "independent"
                       else if (length(cor) == 1L) sprintf("cor = %s", format(cor))
                       else "correlation matrix",
            reported = .admReportedStamp(.rep, out))
}

#' @export
print.covDist <- function(x, ...) {
  nms <- .admCovSpecNames(x)
  cat("<covDist>", length(nms), "covariate(s)\n")
  X <- try(covDraw(unclass(x), n = 4000L), silent = TRUE)
  if (inherits(X, "try-error")) {
    cat("  could not be drawn from:",
        conditionMessage(attr(X, "condition")), "\n")
    return(invisible(x))
  }
  d <- data.frame(
    covariate = nms,
    type = vapply(nms, function(n) {
      sp <- x[[n]]
      if (!is.null(sp$values)) "categorical"
      else if (!is.null(sp$meanlog)) "lognormal"
      else if (is.function(sp$quantile)) "quantile fn"
      else "normal" }, character(1)),
    mean = round(colMeans(X[, nms, drop = FALSE]), 3),
    sd = round(apply(X[, nms, drop = FALSE], 2L, stats::sd), 3),
    row.names = NULL)
  print(d, row.names = FALSE)
  for (n in nms) if (!is.null(x[[n]]$labels)) {
    labels <- rep_len(x[[n]]$labels, length(x[[n]]$values))
    if (length(x[[n]]$labels) == 1L && length(labels) == 2L)
      labels <- c(paste0("not ", labels), labels)
    cat(sprintf("  %s levels: %s\n", n,
        paste(sprintf("%s=%.0f (%.0f%%)", labels, x[[n]]$values,
                      100 * x[[n]]$probs), collapse = ", ")))
  }
  if (length(nms) > 1L) {
    dep <- attr(x, "declared") %||%
           (if (is.function(x[["joint"]])) "joint sampler" else "independent")
    cat("  dependence:", dep, "\n")
    if (length(nms) == 2L)
      cat(sprintf("    realised cor(%s, %s) = %+.3f\n", nms[1L], nms[2L],
                  stats::cor(X[, nms[1L]], X[, nms[2L]])))
  }
  invisible(x)
}

# Is the (coefficient, fixed effect, omega) ridge EXACTLY flat for this covariate? True only where Delta
# certifies as Gaussian -- see the note in .admWarnCovIdentifiability().

# Two independent things can break flatness, and they are decidable at different cost. The covariate's own LAW
# may make u non-normal whatever the model does (a discrete margin has no latent normal score at all); or Delta
# may be a non-affine function of a normal latent. Only the second needs Delta, so the first is settled first.

# When Delta cannot be evaluated -- a hand-built pinfo with no structural values, an unusual model -- fall back
# to the MARGIN. A normal margin under an identity link is the textbook flat case and the one worth warning
# about; anything else is left unwarned, because a nearly-flat likelihood surfaces as an enormous standard error
# that covMethod = "r,s" reports honestly, whereas a false "not identifiable" gets acted on.
.admCovRidgeFlat <- function(ui, pinfo, studies, cv) {
  cd <- NULL
  for (s in studies) if (!is.null(s[["cov_dist"]][[cv]])) {
    cd <- s[["cov_dist"]]; break
  }
  # Declared only as a conditioning VALUE, and the caller has already established every study uses the SAME one.
  # Then the covariate enters as a CONSTANT, so its coefficient is confounded with the fixed effect sharing its
  # argument -- a different flat direction from the (gamma, omega) ridge below, and it needs no certificate.
  if (is.null(cd)) return(TRUE)
  spec <- cd[[cv]]
  # a discrete margin has no latent normal score and can never make Delta normal -- decided without building
  # anything
  if (!is.null(spec[["values"]])) return(FALSE)
  cert <- tryCatch({
    cn <- .admCovSpecNames(cd)
    sp <- .admShiftSpec(ui, cn, pinfo$eta_col_names)
    if (is.null(sp)) NA else {
      ar <- .admShiftRef(cd, cn)
      if (is.null(ar)) NA else {
        g <- .admCovGrid(cd, pinfo$cov_nodes %||% 7L)
        D <- .admShiftDelta(sp, .admShiftStruct(pinfo), g$X, ar)
        if (is.null(D)) NA else {
          D <- as.matrix(D)
          .admShiftGaussOK(D, g$W, g$z, ncol(D))
        }
      }
    }
  }, error = function(e) NA)
  if (!is.na(cert)) return(isTRUE(cert))
  # Delta unavailable: the margin is all there is to go on.
  !is.null(spec[["mu"]]) && !is.null(spec[["sd"]])
}

# -- THE LOADING: one mechanism, no lm.fit, no route -------------------------
#
# The loading of a covariate-reading assignment on the latent normal is the
# RELATIVE gradient d log p / dz; the certificate is that its DIRECTION is
# constant across the latent space.
#
# It's enough that a reader depend on the latents through one linear
# combination -- p = G(b'z) -- for a GH rule to integrate the composition
# exactly, since d log p / dz = (G'(b'z)/G(b'z)) * b has direction b at every
# z, only the magnitude varying with G. Affine, log-affine and single-index
# are that one statement at different G (`const` is G' = 0), so no per-column
# route needs freezing and replaying.
#
# RELATIVE, not raw: d p / dz carries p's units (a clearance and a volume
# can't share one SVD scale), and raw slope is eta-dependent while the
# relative gradient isn't. A genuine covariate-by-eta interaction still
# fails .admCovCollapse's eta = 0.5 re-probe.
#
# f evaluates the readers at a matrix of latent rows, one column per reader;
# z0's base point carries the loading read, the rest certify it.
.ADM_GRAD_H   <- 1e-4
.ADM_GRAD_TOL <- 1e-6      # on 1 - |cos| between gradient directions
.ADM_GRAD_ZERO <- 1e-8     # below this a column is constant, not a direction

.admCovGradB <- function(f, z0, h = .ADM_GRAD_H, i0 = NULL) {
  S <- nrow(z0); nl <- ncol(z0)
  ix <- expand.grid(s = seq_len(S), k = seq_len(nl))
  n  <- nrow(ix)
  Zp <- z0[ix$s, , drop = FALSE]; Zm <- Zp
  ce <- cbind(seq_len(n), ix$k)
  Zp[ce] <- Zp[ce] + h; Zm[ce] <- Zm[ce] - h
  # ONE evaluation for the whole stencil AND the base points, because a reader
  # is an R expression over vectors and the per-call cost is the dispatch.
  V <- f(rbind(Zp, Zm, z0))
  if (is.null(V) || !is.matrix(V) || !all(is.finite(V))) return(NULL)
  m  <- ncol(V)
  P0 <- V[2L * n + seq_len(S), , drop = FALSE]
  D  <- (V[seq_len(n), , drop = FALSE] -
         V[n + seq_len(n), , drop = FALSE]) / (2 * h)
  # WHERE the loading is read: not the first base point, since a link can be
  # STATIONARY there -- (b'z)^3 has a zero gradient at the origin -- and reading
  # a zero would pin the covariate at its median for the whole fit. All columns
  # are read at ONE SHARED base point carrying the most signal, because B has
  # to be the loading matrix AT a latent point for its singular values to be
  # comparable.
  #
  # WHAT IS FROZEN IS THE ORDER, NOT ONE ROW. i0 is a caller-supplied freeze;
  # callers re-aiming an already-admitted design pass back the ordering
  # admission chose, since a coefficient moving between calls could otherwise
  # flip which point carries the most signal and rotate the SVD basis of the
  # same column space between objective evaluations. An ORDER rather than the
  # argmax alone, because the frozen point can go stationary as parameters
  # move while another candidate still reads a good direction; a degenerate
  # point hands off to the NEXT candidate in that fixed order. Pinned by
  # test-collapse-rank-branches.R.
  rel <- vapply(seq_len(m), function(k) max(abs(P0[, k]), 1e-300), numeric(1))
  ord <- if (is.null(i0)) {
    # the ranking is a SELECTION, so a column-constant normaliser is enough
    tot <- rowSums(matrix(vapply(seq_len(m), function(k)
             rowSums(matrix(D[, k], S, nl)^2) / rel[k]^2, numeric(S)), S, m))
    order(tot, decreasing = TRUE)
  } else as.integer(i0)
  # A refusal that is NOT about the base point -- a non-finite column, or the
  # direction certificate failing -- is the whole collapse being refused, so it
  # stops the walk down `ord` instead of being retried one row lower.
  bad <- FALSE
  at_point <- function(i) {
    B  <- matrix(0, nl, m)
    cs <- rep(1, m)
    for (k in seq_len(m)) {
      sc <- abs(P0[i, k])
      # A reader that is ZERO where it is read has no relative scale; fall back
      # to its own size over the base points so the column is still
      # dimensionless.
      if (!is.finite(sc) || sc <= 0) sc <- rel[k]
      G  <- matrix(D[, k], S, nl) / sc
      if (!all(is.finite(G))) { bad <<- TRUE; return(NULL) }
      nr <- sqrt(rowSums(G^2))
      if (max(nr) < .ADM_GRAD_ZERO) next             # constant: B[, k] stays 0
      # Flat AT THIS POINT but not elsewhere: its direction here is noise, and
      # no other point can be substituted for this column alone without reading
      # B at two different latent points at once. The whole point moves on
      # instead.
      if (nr[i] < .ADM_GRAD_ZERO) return(NULL)
      U <- G / nr
      cs[k] <- min(abs(U[nr >= .ADM_GRAD_ZERO, , drop = FALSE] %*% U[i, ]))
      B[, k] <- G[i, ]
    }
    # The certificate is a SINGLE tolerance on a single quantity, checked here
    # rather than by the caller, so there is one place to read it.
    if (!all(is.finite(B)) || any(1 - cs > .ADM_GRAD_TOL)) {
      bad <<- TRUE
      return(NULL)
    }
    B
  }
  for (i in ord) {
    B <- at_point(i)
    if (bad) return(NULL)
    if (!is.null(B)) {
      # the ORDER travels with B: `at` is what a caller freezes and hands back.
      attr(B, "at") <- ord
      return(B)
    }
  }
  NULL
}

# The rank is frozen for a fit, but coefficients can make initially collinear
# readers independent. Probe each estimated structural parameter on both sides
# of its start so admission freezes the largest rank it can see. Refresh still
# checks the invariant: these probes are a cheap admission screen, not a proof.
.admCollapseRank <- function(B, st, mutable, probe, invariant = NULL) {
  rank_of <- function(x) {
    sv <- tryCatch(svd(x), error = function(e) NULL)
    if (is.null(sv) || !length(sv$d)) return(NA_integer_)
    .admSvdRank(sv)
  }
  r <- rank_of(B)
  if (!is.finite(r)) return(NULL)
  if (!is.null(invariant) && !isTRUE(invariant(st, B))) return(NULL)
  for (nm in intersect(mutable, names(st))) for (d in c(-0.1, 0.1)) {
    sp <- st
    sp[[nm]] <- sp[[nm]] + d
    Bp <- tryCatch(probe(sp), error = function(e) NULL)
    rp <- rank_of(Bp)
    if (!is.finite(rp)) return(NULL)
    if (!is.null(invariant) && !isTRUE(invariant(sp, Bp))) return(NULL)
    r <- max(r, rp)
  }
  r
}

# The Cholesky factors a rank screen should look at, one entry at a time. The
# same +/-0.1 step .admCollapseRank takes on a theta, over the triangle L
# actually occupies: a diagonal upward only (a variance leaving zero is what
# reaches a new direction; shrinking one cannot), an off-diagonal both ways.
.admOmegaProbes <- function(L, d = 0.1) {
  if (!is.matrix(L) || !nrow(L)) return(list())
  up  <- all(abs(L[lower.tri(L)]) == 0)
  ix  <- which(if (up) upper.tri(L, diag = TRUE) else lower.tri(L, diag = TRUE),
               arr.ind = TRUE)
  out <- list()
  for (q in seq_len(nrow(ix))) {
    i <- ix[q, 1L]; j <- ix[q, 2L]
    for (s in if (i == j) d else c(-d, d)) {
      Lk <- L; Lk[i, j] <- Lk[i, j] + s
      out[[length(out) + 1L]] <- Lk
    }
  }
  out
}

# VERIFY THE DESIGN, NOT THE CERTIFICATE. What a collapse needs is that the
# reduced design reproduce the LAW of every covariate-reading assignment;
# every affinity or single-index test is only a proxy for it. So evaluate
# the assignments at the design points and compare their weighted moments
# (mean, second moment, and the reciprocal where defined -- a PK parameter
# enters the prediction as both v and 1/v) against a large probe. Costs no
# solves.
#
# Shared by .admCovCollapse's `ver()` and .admJointAdmit's per-cell loop,
# which both carried it inline: same formula either way, only what
# Pr/Pd/Wr/Wd are built from differs.
.admMomentsMatch <- function(Pr, Pd, Wr, Wd, tol) {
  if (is.null(Pr) || is.null(Pd) || ncol(Pr) != ncol(Pd)) return(FALSE)
  for (k in seq_len(ncol(Pr))) {
    tgt <- Pr[, k]; got <- Pd[, k]
    mt  <- sum(Wr * tgt)
    sc  <- max(sqrt(max(sum(Wr * (tgt - mt)^2), 0)), abs(mt),
               .Machine$double.xmin)
    mm  <- list(function(x) x, function(x) x^2)
    if (all(tgt > 0) && all(got > 0)) mm <- c(mm, list(function(x) 1 / x))
    for (f in mm) {
      a1 <- sum(Wr * f(tgt)); a2 <- sum(Wd * f(got))
      if (!is.finite(a1) || !is.finite(a2)) return(FALSE)
      if (abs(a2 - a1) / max(abs(a1), sc) > tol) return(FALSE)
    }
  }
  TRUE
}

# Cross a collapsed continuous covariate design with the EXACT discrete
# enumeration -- the continuous block cycles fastest, so its weights and the
# discrete cells' own columns stay aligned row for row with the design `z` a
# caller needs to carry alongside it. (.admJointDesign replicates eta/Xe itself,
# having no covariate-only counterpart here.)
#
# Shared by .admCovCollapse (admission) and .admCovRefresh (every later re-aim).
# `ix` is returned so the caller can index its own z-matrix by the same
# replication without recomputing it.
.admCrossDiscreteCov <- function(Xc, Wc, cells, pcell, dn, nms) {
  nq <- nrow(Xc); nl <- max(nrow(cells), 1L)
  ix <- rep(seq_len(nq), times = nl)
  Xf <- Xc[ix, , drop = FALSE]
  Wf <- Wc[ix] * rep(pcell, each = nq)
  if (length(dn))
    Xf <- cbind(Xf, cells[rep(seq_len(nl), each = nq), , drop = FALSE])
  Xf <- Xf[, nms, drop = FALSE]
  list(X = Xf, W = Wf / sum(Wf), ix = ix, n_cell = nl)
}

# -- Dimension collapse: cost scales with the RANK, not the covariate count ----
#
# p covariates reaching the model through r < p independent scalars need only
# an r-dimensional integral -- the model can't tell apart covariate vectors
# that give every parameter the same value -- vs n^p for the product grid.
#
# Every continuous covariate is X = F^-1(Phi(z)) for a standard normal z; if
# each reading is affine (log-affine for the multiplicative forms) in z, the
# model depends on z only through B'z (B: p x m loadings). Taking the SVD of
# B, w = U_r' z ~ N(0, I_r) exactly, so a plain r-dim Gauss-Hermite grid on w
# is exact: z = U_r w is a minimum-norm preimage since the model only sees
# B'z through U_r' z.
#
# rank(B) decides everything: three covariates on one parameter give r = 1,
# on three separate parameters r = 3 -- nothing to gain, declines.
#
# Returns a design in .admCovGrid's shape, or NULL when it doesn't apply.
# Evaluates the covariate-reading assignments at given structural thetas,
# covariate values, eta and discrete cell.
#
# Standalone rather than a closure in .admCovCollapse: it must be re-run on
# every objective call at the CURRENT thetas -- see .admCovRefresh().
.admCovProbeAt <- function(pr, st, eta_at, cell, AA) {
  nrw <- nrow(AA)
  ev  <- new.env(parent = asNamespace("rxode2"))
  for (k in names(st)) assign(k, st[[k]], ev)
  # eta_at is a scalar/vector for the covariate collapse and a MATRIX for the
  # joint one, where the etas are part of the latent vector being probed.
  if (is.matrix(eta_at)) {
    for (j in seq_along(pr$eta_names)) assign(pr$eta_names[j], eta_at[, j], ev)
  } else {
    eta_at <- rep_len(eta_at, length(pr$eta_names))
    for (j in seq_along(pr$eta_names)) assign(pr$eta_names[j], eta_at[j], ev)
  }
  for (k in pr$cn) assign(k, AA[, k], ev)
  for (k in pr$dn) assign(k, cell[[k]], ev)
  # A study declares a covariate one of two ways: as a DISTRIBUTION to
  # marginalise over, or as the VALUE it is CONDITIONED at. Only the first is an
  # integral, so only the first appears in the design -- but a conditioned
  # covariate in the SAME assignment still has to be in scope, or the probe
  # cannot evaluate it and the whole study is refused.
  for (k in names(pr$cov_fixed))
    if (!(k %in% pr$cn) && !(k %in% pr$dn)) assign(k, pr$cov_fixed[[k]], ev)
  out <- vector("list", length(pr$hit)); j <- 0L
  for (ii in seq_along(pr$lst)) {
    e <- pr$lst[[ii]]
    if (!isTRUE(pr$is_asgn[ii])) next
    # An assignment that will not evaluate in R -- cp <- linCmt(), an ODE line,
    # anything reaching the solver -- is SKIPPED rather than fatal. If a
    # covariate-reading assignment needed it, THAT one fails and is caught.
    # Bailing on the first unevaluable line refused every model with a linCmt().
    v <- tryCatch(suppressWarnings(eval(e[[3L]], ev)), error = function(e) NULL)
    if (is.null(v)) {
      if (ii %in% pr$hit) return(NULL)
      next
    }
    # ONLY a symbol on the left. An ODE line is `d/dt(central) = ...`, whose LHS
    # is a CALL, and as.character() on it returns a vector -- so assign() bound
    # the value to "/" and warned. The line is still recorded as a reader below
    # if it is one: what it computes is a real function of the covariates, and
    # only the BINDING was meaningless.
    if (is.name(e[[2L]])) assign(as.character(e[[2L]]), v, ev)
    if (ii %in% pr$hit) {
      j <- j + 1L
      # A READER OF DISCRETE COVARIATES ALONE IS CONSTANT WITHIN THE CELL, and a
      # cell is what is being probed: discrete values come in as scalars, so
      # `f <- exp(tf + bsex * SEX)` returned length 1 against nrw probe rows and
      # was rejected, refusing the whole study for a covariate the design handles
      # by ENUMERATION. Recycled it contributes a zero gradient column, which is
      # right: that direction is carried by the discrete cross, not the rotation.
      if (length(v) == 1L) v <- rep(v, nrw)
      if (length(v) != nrw || !all(is.finite(v))) return(NULL)
      out[[j]] <- as.numeric(v)
    }
  }
  out <- Filter(Negate(is.null), out)
  if (length(out) != length(pr$hit)) return(NULL)
  do.call(cbind, out)
}

# Re-aim the collapsed design at the CURRENT structural thetas.
#
# The rotation depends on them: a covariate coefficient is an ESTIMATED
# parameter, and moving it turns the direction the covariates reach the model
# through, so a design built once at admission pins them to the line the STARTING
# values implied and misses the orthogonal variation entirely -- 53 to 163 -2LL
# units out for a 0.1 move in one coefficient.
#
# .adghGrid recomputes the shift path's Delta on every objective call for the
# same reason; this is the collapse's version. What stays fixed at admission is
# everything STRUCTURAL -- rank, node counts, certificate -- none of which a
# coefficient's VALUE can change. Costs no solves.
.admCovRefresh <- function(co, st) {
  # A FAILED REFRESH IS MARKED, not silently absorbed: a re-aim that failed
  # once the optimizer had moved would otherwise score the objective on the
  # wrong line in latent space. The object is still returned (callers read
  # its shape) but carries `stale`, and .adghGrid turns that into an
  # unsolvable point.
  .stale <- function(x) { if (!is.null(x)) x$stale <- TRUE; x }
  if (!is.null(co[["by_cell"]])) {
    ch <- lapply(co$by_cell, .admCovRefresh, st = st)
    if (any(vapply(ch, function(x) is.null(x) || isTRUE(x$stale), logical(1))))
      return(.stale(co))
    nq <- vapply(ch, function(x) nrow(x$X), integer(1))
    X <- do.call(rbind, lapply(seq_along(ch), function(i)
      cbind(ch[[i]]$X,
            co$cells[rep(i, nq[i]), , drop = FALSE])[, co$nms, drop = FALSE]))
    co$X <- X
    co$W <- unlist(Map(function(x, p) x$W * p, ch, co$pcell),
                   use.names = FALSE)
    co$W <- co$W / sum(co$W)
    co$z <- do.call(rbind, lapply(ch, `[[`, "z"))
    co$by_cell <- ch
    co$stale <- NULL
    return(co)
  }
  if (is.null(co) || is.null(co$pr) || is.null(st)) return(.stale(co))
  # Reuse admission's candidate points so a link becoming stationary at one
  # point does not turn an active reader into a constant. Rank and node count
  # remain fixed; only the direction is re-aimed.
  B <- .admCovGradB(function(Z)
         .admCovProbeAt(co$pr, st, 0, co$cell_list[[1L]],
                        .admCovXFromZ(co$cd, co$cn, Z)),
         co$z0, i0 = co[["i0"]])
  if (is.null(B)) return(.stale(co))
  sv <- tryCatch(svd(B), error = function(e) NULL)
  if (is.null(sv) || length(sv$d) < co$r || .admSvdRank(sv) > co$r)
    return(.stale(co))
  U  <- sv$u[, seq_len(co$r), drop = FALSE]
  Sr <- t(U) %*% co$Rc %*% U
  Lr <- tryCatch(chol(Sr), error = function(e) NULL)
  if (is.null(Lr)) return(.stale(co))
  .gg <- .admNodeGridNv(co$nv)
  Xg <- .gg$X; Wg <- .gg$W
  Zc <- Xg %*% Lr %*% t(U)
  Xc <- .admCovXFromZ(co$cd, co$cn, Zc)
  # A refresh that cannot evaluate can only happen where the parameter
  # assignments themselves fail -- a log of a negative, an overflow -- and the
  # solve rejects that region anyway, so the caller reports Inf there.
  if (!all(is.finite(Xc))) return(.stale(co))
  Wc <- Wg / sum(Wg)
  cr <- .admCrossDiscreteCov(Xc, Wc, co$cells, co$pcell, co$dn, co$nms)
  co$X <- cr$X; co$W <- cr$W; co$z <- Zc[cr$ix, , drop = FALSE]
  co$U <- U; co$Lr <- Lr
  co$stale <- NULL
  co
}

# How many nodes ONE COLLAPSED DIRECTION deserves.
#
# It is not cov_nodes: a collapsed direction carries the COMBINED spread of the pc covariate axes it replaced,
# so it needs proportionally more resolution. pc/r is how many axes each direction absorbs on average, so
# r == pc recovers cov_nodes exactly and no collapse claims more than it merged.
.admCovDirNodes <- function(n_nodes, pc, r)
  ceiling(as.numeric(n_nodes) * pc / max(r, 1L))

# The row count a collapsed design prices out to: m^r * n_cell. Shared by
# .admJointDesign's own row-cap check and .admCheckCovariates's
# joint-vs-alternative cost comparison, which a review once caught
# disagreeing before this became one formula.
.admDesignCost <- function(m, r, n_cell) m^r * max(n_cell %||% 1L, 1L)

.admCovCollapse <- function(ui, pinfo, cov_dist, n_nodes, n_probe = 128L,
                            max_rows = 20000L, n_ver = 8192L,
                            cov_fixed = NULL) {
  cd  <- .admCovDistCanon(cov_dist)
  nms <- .admCovSpecNames(cd)
  p   <- length(nms)
  if (p < 2L) return(NULL)
  dsc <- vapply(nms, function(n) !is.null(cd[[n]][["values"]]), logical(1))
  cn  <- nms[!dsc]                     # CONTINUOUS: what collapses
  dn  <- nms[dsc]                      # DISCRETE: enumerated, as strata
  pc  <- length(cn)
  # NOT length(cn): a stratified covariate rides along as a degenerate point spec,
  # which has no axis to merge -- see .admCovNonPoint(). pc still sizes the probe
  # and the latent block; pcm is the DIMENSION COUNT, and only that.
  pcm <- .admCovNonPoint(cd, cn)
  # one continuous covariate is already a one-dimensional integral
  if (pcm < 2L) return(NULL)
  R <- cd[["latentR"]]
  # An opaque user `joint` publishes no latent structure to project along. The
  # `cor` sampler admixr2 builds itself DOES -- it is a Gaussian copula and
  # records latentR -- so a CORRELATED covariate set is workable, not refused.
  if (is.function(cd[["joint"]]) && is.null(R)) return(NULL)
  # latentR is indexed POSITIONALLY, and the refusal, correlation block and
  # discrete enumeration all live in .admCovLatentBlock(), which
  # .admJointCollapse also uses.
  .lb <- .admCovLatentBlock(cd, nms, cn, dn, R)
  if (is.null(.lb)) return(NULL)
  ic <- .lb$ic; id <- .lb$id; Rc <- .lb$Rc; Lc <- .lb$Lc
  cells <- .lb$cells; pcell <- .lb$pcell; cell_list <- .lb$cell_list
  lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (is.null(lst)) return(NULL)
  # DIRECT readers only. An assignment reading an INTERMEDIATE that reads a
  # covariate (cl <- exp(tcl + eta) * wtf) depends on the covariates only
  # through that intermediate, so it adds no direction the span does not
  # already carry -- and including it would double-count the same loading.
  is_asgn <- vapply(lst, function(e) is.call(e) && length(e) == 3L &&
                      (identical(e[[1L]], quote(`<-`)) ||
                       identical(e[[1L]], quote(`=`))), logical(1))
  hit <- which(is_asgn & vapply(lst, function(e)
    is.call(e) && length(e) == 3L &&
      length(intersect(all.vars(e[[3L]]), cn)) > 0L, logical(1)))
  # a covariate inside an if() never appears in `hit`, and the design would
  # then pin it at its median without any probe noticing -- see
  # .admCovInBranch().
  if (.admCovInBranch(lst, c(cn, dn))) return(NULL)
  if (!length(hit)) return(NULL)

  # deterministic latent probe, and the covariate values it maps to
  Z <- tryCatch(suppressWarnings(
         stats::qnorm(randtoolbox::sobol(n_probe, dim = pc, seed = 7L))),
       error = function(e) NULL)
  if (is.null(Z) || !is.matrix(Z) || !all(is.finite(Z))) return(NULL)
  Z <- Z %*% Lc
  # Z is kept for the CERTIFICATE POINTS (z0) below and nothing else: every other
  # reader of the latent space -- gradB, ver() -- maps its own rows itself.
  # A deterministic verification rule over the FULL latent space. Sobol was a
  # noisy yardstick for tail-dominated lognormal moments and refused exact
  # rank-one designs as effects grew. This is the same GH/Smolyak reference
  # .admJointCollapse uses -- see .admVerifyGrid; n_ver is a point budget.
  gv <- .admVerifyGrid(pc, n_ver)
  if (is.null(gv)) return(NULL)
  Wv <- gv$W
  Zv <- gv$X %*% Lc
  Av <- .admCovXFromZ(cd, cn, Zv)
  if (!all(is.finite(Av))) return(NULL)

  # Evaluate the assignments IN ORDER, so an intermediate is defined before the
  # assignment that reads it, and collect the direct readers' values.
  st <- .admShiftStruct(pinfo)
  pr <- list(lst = lst, is_asgn = is_asgn, hit = hit, cn = cn, dn = dn,
             eta_names = pinfo$eta_col_names, cov_fixed = cov_fixed)
  # evaluate the covariate-reading assignments at an ARBITRARY covariate matrix
  # -- the verification compares the design points Xc against the rule's Av
  probe_gen <- function(eta_at, cell, AA, st_use = st) {
    .admCovProbeAt(pr, st_use, eta_at, cell, AA)
  }
  probe_at <- function(AA, cell)     probe_gen(0, cell, AA)
  # THE CERTIFICATE, once, at admission. z0[1, ] is the origin -- where every
  # later refresh reads the loading -- and the rest spread over the latent
  # space to certify that the direction does not move. .admCovGradB refuses the
  # whole collapse if it does, so there is nothing per-column left to record.
  z0 <- rbind(rep(0, pc), Z[c(1L, 8L, 20L, 50L, 97L) %% n_probe + 1L, ,
                            drop = FALSE])
  i0 <- NULL
  gradB <- function(cell, st_use = st, eta_at = 0)
    .admCovGradB(function(ZZ) probe_gen(eta_at, cell,
                                        .admCovXFromZ(cd, cn, ZZ), st_use), z0,
                i0 = i0)
  B <- gradB(cell_list[[1L]])
  if (is.null(B)) return(NULL)
  # FREEZE the base-point ORDER THE FIRST TIME IT IS CHOSEN. Every later call
  # in this admission, and every later .admCovRefresh(), must read the loading
  # at the same row of z0, or a coefficient moving between calls flips which
  # candidate carries the most signal and rotates the SVD basis, stepping the
  # GH design. The order rather than the single winning row, so a link going
  # stationary at the frozen point has a fixed place to fall to.
  i0 <- attr(B, "at")
  # THE LOADING MUST NOT DEPEND ON THE RANDOM EFFECT. A covariate-by-eta
  # interaction (cl <- exp(tcl + b * WT * eta.cl)) has a direction that moves
  # with eta, and the probe at eta = 0 would report b = 0 -- a collapse onto
  # the wrong subspace, silently. Re-probe away from zero and require the
  # same loadings; likewise a covariate-by-SEX interaction differs cell to
  # cell, so re-probe with the STRATUM too.
  chk <- list()
  for (cl in cell_list) {
    chk[[length(chk) + 1L]] <- list(0, cl)
    for (j in seq_along(pinfo$eta_col_names)) {
      x <- numeric(length(pinfo$eta_col_names)); x[j] <- 0.5
      chk[[length(chk) + 1L]] <- list(x, cl)
    }
  }
  invariant <- function(sp, B0)
    all(vapply(chk, function(cc) {
      B2 <- gradB(cc[[2L]], st_use = sp, eta_at = cc[[1L]])
      !is.null(B2) && isTRUE(all.equal(B0, B2, tolerance = 1e-6,
                                       check.attributes = FALSE))
    }, logical(1)))
  # Rank and the eta/stratum certificate must survive the same fitted-parameter
  # probes. Checking them separately misses interactions that start at zero.
  r <- .admCollapseRank(B, st, pinfo$struct_names %||% character(0),
                        function(sp) gradB(cell_list[[1L]], st_use = sp),
                        invariant)
  if (is.null(r) && length(dn)) {
    # Different discrete levels may rotate the SAME low-rank continuous
    # integral differently. Certify each cell independently instead of dropping
    # the whole study to the product grid.
    child_cd <- cd[cn]
    if (!is.null(Rc)) child_cd$latentR <- Rc
    ch <- lapply(cell_list, function(cell)
      .admCovCollapse(ui, pinfo, child_cd, n_nodes, n_probe, max_rows,
                      n_ver, utils::modifyList(cov_fixed %||% list(), cell)))
    if (all(vapply(ch, Negate(is.null), logical(1)))) {
      nr <- vapply(ch, function(x) nrow(x$X), integer(1))
      if (sum(nr) <= max_rows && sum(nr) < n_nodes^pcm * length(ch)) {
        Xf <- do.call(rbind, lapply(seq_along(ch), function(i)
          cbind(ch[[i]]$X,
                cells[rep(i, nr[i]), , drop = FALSE])[, nms, drop = FALSE]))
        Wf <- unlist(Map(function(x, p) x$W * p, ch, pcell), use.names = FALSE)
        return(list(X = Xf, W = Wf / sum(Wf),
                    z = do.call(rbind, lapply(ch, `[[`, "z")),
                    collapsed = TRUE, by_cell = ch, p = p, pc = pc,
                    r = max(vapply(ch, `[[`, numeric(1), "r")),
                    n_cell = length(ch), Rc = Rc, cn = cn, dn = dn,
                    cd = cd, nms = nms, cells = cells, pcell = pcell))
      }
    }
  }
  if (is.null(r)) return(NULL)
  # r == pc is refused: no rank reduction to make, and with the node search gone
  # there is nothing else on this path to gain. The rotation alone buys nothing
  # there -- with B diagonal, U is a permutation and redistributes nothing.
  .sb <- .admSpanBasis(B, r, max_r = pc - 1L)
  if (is.null(.sb)) return(NULL)
  U  <- .sb$U                                           # pc x r, orthonormal
  nn <- as.integer(n_nodes)
  if (nn^r * max(nrow(cells), 1L) > max_rows) return(NULL)

  # w = t(U) z ~ N(0, t(U) Rc U). INDEPENDENT margins give the identity and the
  # ordinary r-dimensional grid; a CORRELATED set factors it instead, which
  # costs one Cholesky and not a single extra point.
  Sr <- t(U) %*% Rc %*% U
  Lr <- tryCatch(chol(Sr), error = function(e) NULL)
  if (is.null(Lr)) return(NULL)

  # The design for one PER-DIRECTION node count.
  build <- function(nv) {
    .gg <- .admNodeGridNv(nv)
    Xg <- .gg$X; Wg <- .gg$W
    Zg <- Xg %*% Lr %*% t(U)                            # preimage z = U w
    # CLAMP before a margin quantile function sees a probability. pnorm() returns
    # exactly 1 from |z| >= 8.3, and the ROTATION reaches further than the
    # one-dimensional node range does -- an r-direction corner sits at sqrt(r)
    # times it, so cov_nodes = 15 already saturates at r = 2. The finite check
    # below caught it, so it was a silent loss of the collapse rather than a wrong
    # answer -- but losing a feature silently is still the wrong outcome.
    Xg2 <- .admCovXFromZ(cd, cn, Zg)
    if (!all(is.finite(Xg2))) return(NULL)
    list(X = Xg2, W = Wg / sum(Wg), z = Zg)
  }

  # Nodes per direction: the CAP, uniform. A search that reduced each direction to where its own moments
  # stopped moving was tried and reverted: it's a measurement at the ADMISSION thetas, and a direction that
  # looks converged there is not converged where the optimizer goes.
  nv <- rep(.admCovDirNodes(nn, pcm, r), r)
  # AND IT MUST BE CHEAPER THAN THE GRID IT REPLACES: r == pcm merges nothing and prices itself at exactly
  # nn^pcm, which this refuses rather than dresses up.
  if (prod(nv) >= nn^pcm) return(NULL)
  if (prod(nv) * max(nrow(cells), 1L) > max_rows) return(NULL)
  dd <- build(nv)
  if (is.null(dd)) return(NULL)
  Xc <- dd$X; Wc <- dd$W; Zc <- dd$z

  # cross the collapsed continuous design with the EXACT discrete enumeration
  cr <- .admCrossDiscreteCov(Xc, Wc, cells, pcell, dn, nms)
  Xf <- cr$X; Wf <- cr$W; ix <- cr$ix

  # VERIFY THE DESIGN, NOT THE CERTIFICATE. What the collapse needs is that
  # the reduced design reproduce the LAW of every covariate-reading
  # assignment; the affinity/single-index proxies tried were not sharp
  # enough (a within-bin spread reports 0.18 for an exact identity link). So
  # evaluate the assignments at the DESIGN points and compare their weighted
  # moments against a large probe -- costs no solves, and an affine case
  # still passes trivially.
  ver <- function(cell, wcell) {
    Pd <- probe_at(Xc, cell)
    if (is.null(Pd)) return(FALSE)
    Pr <- probe_at(Av, cell)
    .admMomentsMatch(Pr, Pd, Wv, wcell, 5e-3)
  }
  for (i in seq_along(cell_list))
    if (!ver(cell_list[[i]], Wc)) return(NULL)

  # U and Lr are published so a SAMPLER can use the same subspace: admc draws sobol(n, dim = n_eta + p) and QMC
  # error grows with dimension, so drawing w in r dimensions and mapping z = U Lr w gives the identical law
  # from a lower-dimensional sequence -- measured, ~2x better covariance at every sample size.
  list(X = Xf, W = Wf, z = Zc[ix, , drop = FALSE],
       collapsed = TRUE, r = r, p = p, pc = pc, m = ncol(B), n_cell = cr$n_cell,
       nv = nv,
       U = U, Lr = Lr, cn = cn, dn = dn, cd = cd, nms = nms,
       cells = cells, pcell = pcell,
       # everything .admCovRefresh() needs to redo the rotation at the CURRENT
       # structural thetas -- the probe ingredients, not a closure, which would
       # capture its whole defining environment and has to survive being shipped
       # to a daemon. st/Z are NOT kept: .admCovRefresh re-derives the loading
       # from `pr` and its own `st` argument alone.
       pr = pr, Rc = Rc, cell_list = cell_list, z0 = z0, i0 = i0)
}

# =============================================================================
# PROJECTED NODE DESIGN -- a conditional source on span(source, analysis)
# =============================================================================
#
# A node's likelihood term depends on where the node sits only through what the
# SOURCE predicts there and what the ANALYSIS model predicts there -- two
# numbers when both are allometric, whatever p is. So grid the pair, not the
# covariates: J^2 replaces J^p, exactly, since a lognormal latent makes the pair
# bivariate normal. Measured via datagen(): 729 nodes -342.37990291 against 81
# nodes -342.37990292. Needs log-linear maps (.admCovCollapse() declines the
# rest) and lognormal margins (normal ones carry a ~0.1 bias that does not
# shrink with J). Issue #148 has the measurements.

# The latent subspace a model's covariate dependence lives in, or NULL where
# there is nothing to reduce. Off .admCovCollapse(), which already probes the
# assignments, refuses a loading that moves with eta or a discrete cell, and
# verifies the reduced design reproduces their law.
.admCovDirections <- function(ui, pinfo, cov_dist, n_nodes = 7L) {
  co <- tryCatch(.admCovCollapse(ui, pinfo, cov_dist, n_nodes),
                 error = function(e) NULL)
  if (is.null(co) || is.null(co$U)) return(NULL)
  list(U = co$U, r = co$r, pc = co$pc, cn = co$cn, Rc = co$Rc)
}

# EVERY direction the optimizer can reach, not just the one at the starting
# values. .admExpandStrata() bakes the nodes into fixed `cov` values and drops
# `cov_dist`, so unlike .admCovRefresh()'s per-call re-aim the span has to stay
# valid for the whole fit. Re-aiming at a perturbed value of each estimated
# coefficient enumerates the reachable set, exactly so while the loading is
# linear in them. Coefficients the covariates do not reach cost no rank.
# The atoms of the projected measure on a j-per-axis cloud.
#
# OFF THE COVARIATE VALUES, not the latent. `Q` is a latent basis, and z and
# log(x) are the same direction only while the margin is untruncated -- the
# whole reason the truncated branch exists is that truncation bends that map,
# so projecting z would recombine the wrong coordinates. `A` carries the
# loadings on log(x), where the pair IS linear.
#
# A TRUNCATED margin is a range on the FULL-margin latent, recorded as `.band`
# = [F(a), F(b)], and the correlation couples the full latents. The atoms are
# therefore drawn from the correlated normal TRUNCATED TO THAT BOX, coordinate
# by coordinate: each from its conditional normal given the ones before,
# truncated to its own band, by quadrature on the mapped interval, with the
# band's conditional probability folded into the weight. Rotating a plain grid
# by chol(Rss) and reading each margin through its own uniform instead -- the
# old construction -- applied the correlation to positions INSIDE the bands,
# so a correlated partner never felt a range (E[WT] 75 against 67.6 for CRCL
# enrolled at 15-40, rho 0.6). Each atom is returned on the margin's own score
# z = qnorm(u), u its position inside its band, which is what the strata code
# reads it through (and maps back to the full latent with `.band`). Without a
# truncated margin the old construction is kept, bit for bit.
.admCovCloud <- function(cov_dist, cn, Rss, A, j) {
  band <- lapply(cn, function(v) cov_dist[[v]][[".band"]] %||% c(0, 1))
  if (all(vapply(band, function(b) b[1L] <= 0 && b[2L] >= 1, logical(1)))) {
    gg <- .adghNodeGrid(j, length(cn))
    z0 <- gg$X %*% chol(Rss)
    x0 <- vapply(seq_along(cn), function(k)
      .admCovQuantile(cov_dist[[cn[k]]], .admCovU(z0[, k])), numeric(nrow(z0)))
    return(list(z = z0, w = as.numeric(gg$W / sum(gg$W)), su = log(x0) %*% A))
  }
  g1 <- .adghNodeGrid(j, 1L)
  ug <- stats::pnorm(as.numeric(g1$X)); wg <- as.numeric(g1$W / sum(g1$W))
  d  <- length(cn)
  zf <- matrix(0, 1L, 0L); w <- 1                  # full-latent atoms so far
  for (k in seq_len(d)) {
    if (k == 1L) { m <- 0; s <- 1 } else {
      B <- Rss[k, seq_len(k - 1L), drop = FALSE] %*%
        solve(Rss[seq_len(k - 1L), seq_len(k - 1L), drop = FALSE])
      m <- as.numeric(zf %*% t(B))
      s <- sqrt(max(Rss[k, k] - as.numeric(B %*% Rss[seq_len(k - 1L), k]), 1e-12))
    }
    pa <- stats::pnorm((stats::qnorm(band[[k]][1L]) - m) / s)
    pb <- stats::pnorm((stats::qnorm(band[[k]][2L]) - m) / s)
    nr <- nrow(zf)
    i  <- rep(seq_len(nr), each = length(ug))
    uu <- rep(ug, times = nr)
    zk <- m[i] + s * stats::qnorm(pa[i] + uu * (pb[i] - pa[i]))
    w  <- w[i] * rep(wg, times = nr) * (pb[i] - pa[i])
    zf <- cbind(zf[i, , drop = FALSE], zk)
    # an atom whose band probability underflowed carries no weight, and its
    # +/-Inf coordinate would turn the next coordinate's mean into NaN
    keep <- w > 0 & is.finite(zk)
    if (!any(keep))
      stop("admixr2: the enrolled ranges leave no mass under the declared ",
           "correlation.", call. = FALSE)
    zf <- zf[keep, , drop = FALSE]; w <- w[keep]
  }
  # back to each margin's position inside its band, the score the caller reads
  u  <- vapply(seq_len(d), function(k)
    (stats::pnorm(zf[, k]) - band[[k]][1L]) / (band[[k]][2L] - band[[k]][1L]),
    numeric(nrow(zf)))
  u  <- matrix(pmin(pmax(u, 1e-15), 1 - 1e-15), ncol = d)
  x0 <- vapply(seq_len(d), function(k)
    .admCovQuantile(cov_dist[[cn[k]]], u[, k]), numeric(nrow(zf)))
  list(z = stats::qnorm(u), w = w / sum(w), su = log(matrix(x0, ncol = d)) %*% A)
}

# Location and scale of the projected measure.
.admCovLoc <- function(su, w) {
  mu <- colSums(su * w)
  list(mu = mu,
       sd = sqrt(pmax(colSums(sweep(su, 2L, mu)^2 * w), .Machine$double.eps)))
}

# Smooth NONLINEAR probes of the projected coordinates, on a GIVEN
# normalisation.
#
# The recombination reproduces the polynomial moments in its basis exactly, by
# construction, so agreeing on them measures nothing; a likelihood integrand is
# not a polynomial. `nrm` is fixed by the caller rather than re-estimated here,
# because standardising each cloud by its own mean and sd compares shape and
# nothing else -- Z and 10 + 2*Z come out identical that way, so a shift or a
# rescale between two clouds would read as converged.
.admCovProbes <- function(su, w, nrm) {
  r <- ncol(su)
  S <- sweep(sweep(su, 2L, nrm$mu), 2L, nrm$sd, "/")
  dirs <- if (r == 1L) matrix(1, 1L, 1L) else
    rbind(diag(r), matrix(1 / sqrt(r), 1L, r),
          matrix(c(1, -1, rep(0, r - 2L)) / sqrt(2), 1L, r))
  as.numeric(t(apply(dirs, 1L, function(d) {
    v <- as.numeric(S %*% d)
    c(sum(w * exp(0.6 * v)), sum(w * stats::plogis(v)), sum(w * cos(v)))
  })))
}

.admCovProbeErr <- function(a, b) max(abs(a - b) / (abs(b) + 1))

# Probes AND the mean and scale they were normalised away from: the probes
# cannot see a shift or a rescale, so those are compared on their own.
.admCovCloudErr <- function(x, y) {
  max(.admCovProbeErr(x$p, y$p),
      .admCovProbeErr(x$m$mu, y$m$mu), .admCovProbeErr(x$m$sd, y$m$sd))
}

# Nodes per axis for the truncated cloud, or NULL when no size fits.
#
# The cloud is j^p atoms and the moment matrix is that many rows by
# choose(d + r, r) columns, and neither is bounded by the node count the design
# ends up with: six continuous covariates at j = 15 is 11.4 million atoms and
# about 7 GB of basis alone, for a design that retains 78 nodes. Budgeted
# BEFORE anything is allocated, so an over-budget projection is declined at
# admission and the product grid is kept.
.admCovFineJ <- function(p, r, n_nodes, j_max = 15L, max_bytes = 2^30) {
  if (p < 1L) return(NULL)
  nc <- choose(.admCovMomentDegree(as.integer(n_nodes)^r, r) + r, r)
  for (j in seq.int(min(as.integer(j_max), 21L), 3L)) {
    n <- as.numeric(j)^p
    # the recombination cannot match more moments than it has atoms
    if (n >= nc && 8 * n * (p + r + nc) <= max_bytes) return(as.integer(j))
  }
  NULL
}

# REFINE OR REJECT the truncated cloud. Returns the nodes per axis to use, or
# NULL to decline the projection and keep the product grid.
#
# TWO ERRORS, AND THEY ANSWER TO DIFFERENT THINGS, so they are gated
# separately rather than against one number.
#
# The cloud's own quadrature error is what refining j removes, and it is read
# against the next coarser cloud -- location and scale included, since the
# probes are normalised and cannot see a shift.
#
# The recombination's is not. It reproduces the polynomial moments in its basis
# exactly (its mean and scale come back at 1e-16) and the nonlinear integrands
# a likelihood contains only to the accuracy its ATOM COUNT allows, and that
# count is set by the node budget, not by j: measured, it sits at 0.9e-03 to
# 2.8e-03 for the admitted rank-two designs. Gating it at the cloud's tolerance
# would decline every truncated design; gating it at nothing would ship the
# rank-three case, whose 20 atoms leave it at 2e-02 to 6e-02 locally -- and
# under 1e-02 at one j on another platform, admitted with a 1e-03 objective
# gap, so the bound sits between the two. Its bound is set where the
# end-to-end objective error stays at the 1e-05 level -- see
# test-integration-projected-convergence.R, which measures that rather than
# assuming it.
.admCovCloudCertify <- function(cov_dist, cn, Rss, A, r, n_nodes,
                                j_max, tol = 1e-3, tol_recomb = 5e-3) {
  cand <- Filter(function(j) j <= j_max, c(7L, 9L, 11L, 13L, 15L, 17L, 21L))
  if (length(cand) < 2L) return(NULL)
  deg  <- .admCovMomentDegree(as.integer(n_nodes)^r, r)
  prev <- NULL; nrm <- NULL; e_prv <- Inf
  for (j in cand) {
    cl <- tryCatch(.admCovCloud(cov_dist, cn, Rss, A, j), error = function(e) NULL)
    if (is.null(cl) || !all(is.finite(cl$su))) return(NULL)
    m <- .admCovLoc(cl$su, cl$w)
    # FIXED ONCE, so every cloud and every rule is read on one set of
    # coordinates rather than on its own.
    if (is.null(nrm)) nrm <- m
    ref <- list(p = .admCovProbes(cl$su, cl$w, nrm), m = m)
    rc  <- tryCatch(.admCovRecombine(.admCovMomentBasis(cl$su, deg), cl$w),
                    error = function(e) NULL)
    if (is.null(rc) || !length(rc$i)) return(NULL)
    su_c <- cl$su[rc$i, , drop = FALSE]
    got  <- list(p = .admCovProbes(su_c, rc$w, nrm),
                 m = .admCovLoc(su_c, rc$w))
    e_rec <- .admCovCloudErr(got, ref)
    if (!is.null(prev)) {
      e_cld <- .admCovCloudErr(prev, ref)
      # the recombination at BOTH resolutions the cloud check compares: which
      # atoms survive turns on rounding-level ties in the elimination, so one
      # resolution can dip under the bound by luck (it did, on another
      # platform, for a rule 2e-02 out everywhere else)
      e_rc2 <- max(e_rec, e_prv)
      if (e_cld < tol && e_rc2 < tol_recomb)
        return(list(j = j, cloud = e_cld, recomb = e_rc2))
    }
    prev <- ref; e_prv <- e_rec
  }
  NULL
}

# Substitute every already-assigned intermediate into an expression, so the
# loading is read off the covariates themselves rather than a name.
.admCovSubst <- function(e, env) {
  if (!length(env)) return(e)
  do.call("substitute", list(e, env))
}

# Names written anywhere other than a top-level assignment.
#
# An `if` can rewrite an intermediate that a covariate exponent later reads,
# and a straight-line walk keeps the earlier value: it then differentiates an
# expression the solver does not execute. Those names are not the branch's
# covariates, so .admCovInBranch() does not see them.
.admCovCondNames <- function(lst) {
  out <- character(0)
  walk <- function(e, top) {
    if (!is.call(e)) return(invisible(NULL))
    if (length(e) == 3L && (identical(e[[1L]], quote(`<-`)) ||
                            identical(e[[1L]], quote(`=`)))) {
      if (!top) out <<- c(out, all.vars(e[[2L]]))
      walk(e[[3L]], FALSE)
      return(invisible(NULL))
    }
    for (i in seq_along(e)[-1L])
      tryCatch(walk(e[[i]], FALSE), error = function(z) NULL)
    invisible(NULL)
  }
  for (e in lst) tryCatch(walk(e, TRUE), error = function(z) NULL)
  unique(out)
}

# Is the covariate loading CONSTANT in the estimated parameters?
#
# Symbolic, not sampled. The loading of an assignment on covariate x is
# x * dlog(rhs)/dx, and baking the nodes into fixed `cov` values is only safe
# if every estimated parameter's derivative of that is identically zero. No
# probe can establish this: `(ALB/40)^(.18 + b1*b2)` has a zero derivative in
# each coefficient at b1 = b2 = 0 and a nonzero one everywhere else, so a check
# that evaluates admits it where one that DIFFERENTIATES refuses it. NA when it
# cannot be decided -- no Deriv, an expression that will not differentiate --
# and the caller reads anything but TRUE as a decline.
.admCovLoadingInvariant <- function(ui, cn, free) {
  if (!length(free)) return(TRUE)
  if (!requireNamespace("Deriv", quietly = TRUE)) return(NA)
  lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (is.null(lst)) return(NA)
  is0 <- function(d) (is.numeric(d) && length(d) == 1L && d == 0) ||
                     identical(d, 0)
  env <- list()
  # A value a branch can rewrite, and anything downstream of one, is not what
  # the straight-line substitution says it is.
  taint <- .admCovCondNames(lst)
  for (e in lst) {
    if (!(is.call(e) && length(e) == 3L &&
          (identical(e[[1L]], quote(`<-`)) || identical(e[[1L]], quote(`=`)))))
      next
    nm  <- as.character(e[[2L]])
    raw <- all.vars(e[[3L]])
    rhs <- .admCovSubst(e[[3L]], env)
    env[[nm]] <- rhs
    if (length(intersect(raw, taint))) taint <- union(taint, nm)
    if (!length(intersect(all.vars(rhs), cn))) next
    if (length(intersect(c(nm, raw), taint))) return(NA)
    for (v in intersect(all.vars(rhs), cn)) {
      lo <- tryCatch(Deriv::Simplify(call("*", as.name(v),
              Deriv::Deriv(call("log", rhs), v, cache.exp = FALSE))),
              error = function(e) NULL)
      if (is.null(lo)) return(NA)
      for (m in free) {
        d <- tryCatch(Deriv::Simplify(Deriv::Deriv(lo, m, cache.exp = FALSE)),
                      error = function(e) NULL)
        if (is.null(d)) return(NA)
        if (!is0(d)) return(FALSE)
      }
    }
  }
  TRUE
}

# The analysis model's directions, once its loading is certified to hold still.
#
# .admExpandStrata() bakes the nodes into fixed `cov` values and the studies
# lose their `cov_dist`, so unlike .admCovRefresh()'s per-call re-aim the span
# has to stay valid for the whole fit. Certified symbolically rather than
# probed, so an interacting or nonlinearly parameterised loading is refused on
# the identity rather than on where it happens to sit.
.admCovReachable <- function(ui, pinfo, cov_dist, n_nodes = 7L) {
  co <- tryCatch(.admCovCollapse(ui, pinfo, cov_dist, n_nodes),
                 error = function(e) NULL)
  if (is.null(co) || is.null(co$U)) return(NULL)
  fx   <- ui$iniDf$name[which(ui$iniDf$fix %in% TRUE)]
  free <- setdiff(intersect(pinfo$struct_names, ui$iniDf$name), fx)
  if (!isTRUE(.admCovLoadingInvariant(ui, co$cn, free))) return(NULL)
  list(U = co$U, r = co$r, pc = co$pc, cn = co$cn, Rc = co$Rc)
}

# The span of several such subspaces, as a design to integrate on.
#
# RANK FIXED AT THE SUM, not measured: the directions go parallel wherever the
# analysis model agrees with the source, and a design that changes shape there
# steps the objective mid-fit. Fixed r = 2 agrees with an adaptive r = 1 to
# 3e-7, so it costs nothing; unused directions leave the integrand constant.
.admCovSpan <- function(dirs, Rc, pc) {
  dirs <- Filter(Negate(is.null), dirs)
  if (!length(dirs)) return(NULL)
  r <- sum(vapply(dirs, `[[`, integer(1), "r"))
  if (r >= pc) return(NULL)            # prices at the full grid or worse

  B  <- do.call(cbind, lapply(dirs, `[[`, "U"))
  # r is the SUM of the input ranks, so B cannot exceed it; max_r is the same
  # no-reduction test the other two make.
  .sb <- .admSpanBasis(B, r, max_r = pc - 1L)
  if (is.null(.sb)) return(NULL)
  Q  <- .sb$U
  Sr <- t(Q) %*% Rc %*% Q
  Lr <- tryCatch(chol(Sr), error = function(e) NULL)
  if (is.null(Lr)) return(NULL)
  list(Q = Q, Lr = Lr, r = r, pc = pc, cn = dirs[[1L]]$cn)
}

# Reduce a weighted cloud to a few atoms with the SAME bivariate moments.
#
# Caratheodory: a measure on the plane matching M moments needs at most M atoms,
# and they can be taken from the cloud itself -- so the kept nodes come with
# their covariate vectors already attached. Each step walks the weights along a
# null direction of the moment matrix until one hits zero, which changes no
# moment and removes one atom.
#
# This is what makes a TRUNCATED margin workable. The projected measure is then
# supported on a polygon with kinks, so no Gaussian rule fits it -- but its atoms
# cost arithmetic and no solves, and recombination reproduces their integral
# exactly. Accuracy becomes the cloud's, at the node count of a small rule:
# measured at 90% truncation, 45 nodes give -3.7e-04 where the product grid's
# 729 give 5.5e-03 and the Gaussian rule is stuck at -8.0e-03 forever.
.admCovRecombine <- function(P, w, tol = 1e-13) {
  M <- ncol(P)
  keep <- which(w > 0)
  while (length(keep) > M) {
    blk <- keep[seq_len(min(2L * M, length(keep)))]
    m   <- length(blk)
    # ONE factorisation per BLOCK, not per atom. The null space of the moment
    # map restricted to 2M atoms has dimension M, so a single complete QR buys
    # M eliminations where the obvious loop pays a QR for each -- measured 17.8s
    # against 0.4s on a 3375-atom cloud.
    NS <- tryCatch(qr.Q(qr(P[blk, , drop = FALSE]),
                        complete = TRUE)[, seq.int(M + 1L, m), drop = FALSE],
                   error = function(e) NULL)
    if (is.null(NS) || !ncol(NS)) break
    wb <- w[blk]
    for (j in seq_len(ncol(NS))) {
      nv  <- NS[, j]
      pos <- nv > tol
      if (!any(pos)) { nv <- -nv; pos <- nv > tol }
      if (!any(pos)) next
      k   <- which(pos)[which.min(wb[pos] / nv[pos])]
      wb  <- wb - (wb[k] / nv[k]) * nv
      wb[k] <- 0
      wb[wb < tol] <- 0
      # Hold the zeroed atom at zero for the directions still to be used: one
      # step of elimination on the basis, which is what keeps the block's later
      # moves inside the same null space.
      if (j < ncol(NS)) {
        cj <- NS[k, seq.int(j + 1L, ncol(NS))]
        NS[, seq.int(j + 1L, ncol(NS))] <-
          NS[, seq.int(j + 1L, ncol(NS)), drop = FALSE] -
          outer(nv, cj / nv[k])
      }
    }
    w[blk] <- wb
    keep <- keep[w[keep] > 0]
  }
  list(i = keep, w = w[keep] / sum(w[keep]))
}

# Exponent vectors of every monomial in `r` coordinates up to total degree `d`,
# lowest degree first so the recombination drops the highest moments first.
.admCovMonomials <- function(d, r) {
  g <- as.matrix(expand.grid(rep(list(0:d), r)))
  g <- g[rowSums(g) <= d, , drop = FALSE]
  g[order(rowSums(g)), , drop = FALSE]
}

# Monomials in the projected coordinates up to total degree `d`, standardised so
# the QR stays conditioned. One column of `Z` per direction: a direction left
# out of the basis gets no moment constraint, so the retained atoms need not
# reproduce even its mean.
.admCovMomentBasis <- function(Z, d) {
  Z  <- as.matrix(Z)
  zs <- lapply(seq_len(ncol(Z)), function(j) {
    v <- Z[, j]
    (v - mean(v)) / max(stats::sd(v), .Machine$double.eps)
  })
  ex <- .admCovMonomials(d, ncol(Z))
  do.call(cbind, lapply(seq_len(nrow(ex)), function(k) {
    p <- rep(1, nrow(Z))
    for (j in seq_len(ncol(Z))) if (ex[k, j]) p <- p * zs[[j]]^ex[k, j]
    p
  }))
}

# The largest total degree whose moment count fits in `n` nodes, in `r`
# coordinates: choose(d + r, r) monomials have total degree at most `d`.
.admCovMomentDegree <- function(n, r = 2L) {
  d <- 0L
  while (choose(d + 1L + r, r) <= n) d <- d + 1L
  d
}

# Covariate values and weights for a span, crossed with the exact discrete
# enumeration. Same construction as .admCovCollapse()'s own design -- z = U w
# through the margins -- so the two cannot drift apart.
.admCovProjDesign <- function(sp, cd, cn, dn, nms, n_nodes) {
  .gg <- .admNodeGridNv(rep(as.integer(n_nodes), sp$r))
  Zg  <- .gg$X %*% sp$Lr %*% t(sp$Q)
  Xg  <- .admCovXFromZ(cd, cn, Zg)
  if (!all(is.finite(Xg))) return(NULL)      # a margin quantile saturated
  W <- .gg$W / sum(.gg$W)
  if (!length(dn)) return(list(X = Xg, W = W, z = Zg, r = sp$r))
  .lb <- .admCovLatentBlock(cd, nms, cn, dn, cd[["latentR"]])
  if (is.null(.lb)) return(NULL)
  cr <- .admCrossDiscreteCov(Xg, W, .lb$cells, .lb$pcell, dn, nms)
  list(X = cr$X, W = cr$W, z = Zg[cr$ix, , drop = FALSE], r = sp$r)
}

# =============================================================================
# JOINT COLLAPSE -- etas and covariates in ONE latent space
# =============================================================================
#
# The eta grid (n_nodes^n_eta) and the covariate design are crossed as if
# independent, but often aren't: an eta and a covariate index can reach the
# model through the SAME sum, e.g.
#
#   cl <- exp(tcl + eta.cl) * (W1/70)^b1 * (W2/70)^b2 * (W3/70)^b3
#
# which in the joint latent space is ONE direction, not four. The bound is
# structural: with xi = (eta_std, z) standard normal in both blocks,
#
#   log theta = a + B' xi        B's eta rows scale with L = chol(Omega)
#
# rank(B) <= the number of PARAMETERS reached, however many etas and
# covariates there are, so a two-parameter model never needs more than a
# two-dimensional design.
#
# THE ROTATION MOVES WITH THE FIT for two reasons rather than the covariate
# collapse's one: the coefficients are estimated, AND Omega enters B through
# L. So it's re-aimed on every objective call; only the structural part is
# fixed at admission.
.admJointCollapse <- function(ui, pinfo, cov_dist, n_nodes, s = NULL,
                              out_var = NULL,
                              n_probe = 512L, max_rows = 20000L,
                              n_ver = 8192L, cov_fixed = NULL,
                              eta_nodes = n_nodes) {
  ne <- pinfo$n_eta
  if (!is.finite(ne) || ne < 1L) return(NULL)
  cd  <- .admCovDistCanon(cov_dist)
  nms <- .admCovSpecNames(cd)
  dsc <- vapply(nms, function(n) !is.null(cd[[n]][["values"]]), logical(1))
  cn  <- nms[!dsc]                    # CONTINUOUS: what rotates
  dn  <- nms[dsc]                     # DISCRETE: enumerated, as strata
  pc  <- length(cn)
  # A discrete covariate is a stratum, not a direction -- it has no latent
  # normal to rotate into. It is crossed with the continuous design exactly as
  # .admCovCollapse crosses it, so the two constructions stack instead of one
  # disqualifying the other (sex, genotype, formulation used to turn the
  # whole joint path off). A degenerate point margin is not a direction
  # either -- see .admCovNonPoint(); pc sizes the latent block, pcm counts
  # DIMENSIONS.
  pcm <- .admCovNonPoint(cd, cn)
  if (pcm < 1L) return(NULL)
  R <- cd[["latentR"]]
  if (is.function(cd[["joint"]]) && is.null(R)) return(NULL)
  # The identical four steps .admCovCollapse takes -- see .admCovLatentBlock().
  .lb <- .admCovLatentBlock(cd, nms, cn, dn, R)
  if (is.null(.lb)) return(NULL)
  ic <- .lb$ic; id <- .lb$id; Rc <- .lb$Rc; Lc <- .lb$Lc
  cells <- .lb$cells; pcell <- .lb$pcell; cell_list <- .lb$cell_list
  lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (is.null(lst)) return(NULL)
  is_asgn <- vapply(lst, function(e) is.call(e) && length(e) == 3L &&
                      (identical(e[[1L]], quote(`<-`)) ||
                       identical(e[[1L]], quote(`=`))), logical(1))
  # DIRECT readers of a covariate OR an eta -- the joint space spans both, so a
  # parameter carrying only an eta is as much a direction as one carrying only
  # covariates.
  lat <- c(cn, dn, pinfo$eta_col_names)
  hit <- which(is_asgn & vapply(lst, function(e)
    is.call(e) && length(e) == 3L &&
      length(intersect(all.vars(e[[3L]]), lat)) > 0L, logical(1)))
  # A latent used inside an if() never appears in `hit`; omitting an eta would
  # pin that random effect at zero without any probe noticing.
  if (.admCovInBranch(lst, lat)) return(NULL)
  if (!length(hit)) return(NULL)
  pr <- list(lst = lst, is_asgn = is_asgn, hit = hit, cn = cn,
             dn = dn, eta_names = pinfo$eta_col_names,
             cov_fixed = cov_fixed)
  nl <- ne + pc
  # The dimension count the node cap and the price are read from; nl is the
  # latent block's SIZE, which a point margin still occupies.
  nl_m <- ne + pcm
  mkXi <- function(n, seed) {
    Z <- tryCatch(suppressWarnings(
           stats::qnorm(randtoolbox::sobol(n, dim = nl, seed = seed))),
         error = function(e) NULL)
    if (is.null(Z) || !is.matrix(Z) || !all(is.finite(Z))) return(NULL)
    Z
  }
  Xi <- mkXi(n_probe, 13L)
  if (is.null(Xi)) return(NULL)
  # THE VERIFICATION REFERENCE IS DETERMINISTIC WHERE IT CAN AFFORD TO BE. A Sobol average as the reference
  # made admission measure its OWN error rather than the design's: a design exact by construction came out at
  # 1e-15 and was REFUSED because Sobol's own error sat above the 5e-3 tolerance. A GH product rule over the
  # full nl-dimensional latent space is exact for these integrands and CHEAPER, and not circular: the design is
  # GH on the rank-r ROTATED subspace at m nodes, the reference is over the FULL space. Where the product rule
  # stops being affordable SMOLYAK takes over; `n_ver` is a POINT BUDGET, with a Sobol count only where neither
  # rule builds.
  .gv <- .admVerifyGrid(nl, n_ver)
  if (!is.null(.gv)) {
    Xv <- .gv$X
    Wv <- .gv$W
  } else {
    Xv <- mkXi(n_ver, 17L)
    if (is.null(Xv)) return(NULL)
    Wv <- rep(1 / nrow(Xv), nrow(Xv))
  }
  # r, m and routes are settled by .admJointAdmit() but declared HERE holding
  # NULL, which is load-bearing: `$` PARTIAL-MATCHES on lists, and while `m`
  # was absent jc$m resolved to jc$max_rows, so the row cap compared m^r
  # against itself and rejected every design silently. The [[ ]] reads
  # downstream stay as a second line of defence.
  #
  # The base points the loading is read at and certified over. z0[1, ] is the
  # ORIGIN, where every later refresh reads too, so a refresh differs from
  # admission only through the thetas.
  z0 <- rbind(rep(0, nl), Xi[c(1L, 8L, 20L, 50L, 97L) %% nrow(Xi) + 1L, ,
                            drop = FALSE])
  # Xv/Wv are the VERIFICATION rule and nothing else reads them: .admJointAdmit
  # scores the design against them once and then drops them.
  list(pr = pr, cn = cn, cd = cd, nms = nms, Rc = Rc, Lc = Lc, ne = ne, pc = pc,
       nl = nl, nl_m = nl_m, pc_m = pcm,
       Xv = Xv, Wv = Wv, z0 = z0,
       n_nodes = as.integer(n_nodes), eta_nodes = as.integer(eta_nodes),
       max_rows = max_rows, joint = TRUE,
       dn = dn, cells = cells, pcell = pcell,
       cell_list = cell_list, n_cell = max(nrow(cells), 1L),
       r = NULL, m = NULL, struct_names = pinfo$struct_names %||% character(0))
}

# The covariate values a latent block maps to, with the same clamp the collapse
# and the sampler use: pnorm() saturates at exactly 1 from |z| >= 8.3, and a
# rotation reaches further than the one-dimensional node range.
.admJointCov <- function(jc, Zc) {
  .admCovXFromZ(jc$cd, jc$cn, Zc)
}

# The joint loading, over the WHOLE latent vector xi = (eta block, covariate
# block). It is .admCovGradB again with no special case: an eta direction is a
# latent normal coordinate like any other. A model collapses on what it DOES,
# not on how it was spelled.
.admJointB <- function(jc, st, L, cell = NULL, z0 = NULL, i0 = NULL) {
  cl <- cell %||% jc$cell_list[[1L]]
  f <- function(XX) {
    Zc <- XX[, jc$ne + seq_len(jc$pc), drop = FALSE] %*% jc$Lc
    Et <- XX[, seq_len(jc$ne), drop = FALSE] %*% t(L)
    .admCovProbeAt(jc$pr, st, Et, cl, .admJointCov(jc, Zc))
  }
  .admCovGradB(f, z0 %||% jc$z0, i0 = i0)
}

# Re-aim the joint design at the CURRENT parameters, and build it.
#
# i0 is READ from jc, never chosen here: .admJointAdmit() freezes the base-point order the first time B is
# computed, and every later refresh must read the loading at that same order, or a coefficient moving between
# calls rescales B's columns differently and steps the GH design.
.admJointDesign <- function(jc, st, L) {
  B <- .admJointB(jc, st, L, i0 = jc[["i0"]])
  if (is.null(B)) return(NULL)
  # [[ ]] not $: `$` PARTIAL-MATCHES on lists, so jc$m silently resolved to
  # jc$max_rows and the row cap then rejected every design. Both are deliberately
  # absent until admission fixes them, which is exactly the case partial matching
  # turns into a wrong answer instead of a NULL.
  .sb <- .admSpanBasis(B, jc[["r"]], max_r = jc$nl)
  if (is.null(.sb)) return(NULL)
  r <- .sb$r; U <- .sb$U
  # the cap lesson from .admCovDirNodes, over the joint space: a direction
  # absorbs (n_eta + pc)/r axes, so it needs that much more resolution than one
  m <- jc[["m"]] %||% ceiling(
    ((jc$eta_nodes %||% jc$n_nodes) * jc$ne +
       jc$n_nodes * (jc$pc_m %||% jc$pc)) / r)
  nl_c <- jc$n_cell %||% 1L
  if (.admDesignCost(m, r, nl_c) > jc$max_rows) return(NULL)
  g  <- .adghNodeGrid(m, r)
  Xz <- g$X %*% t(U)                                   # preimage xi = U w
  Xe <- Xz[, seq_len(jc$ne), drop = FALSE]
  eta <- Xe %*% t(L)
  colnames(eta) <- jc$pr$eta_names
  Zc <- Xz[, jc$ne + seq_len(jc$pc), drop = FALSE] %*% jc$Lc
  X  <- .admJointCov(jc, Zc)
  if (!all(is.finite(X)) || !all(is.finite(eta))) return(NULL)
  Wg <- g$W / sum(g$W)
  # CROSS the rotated continuous design with the exact discrete enumeration.
  # Same stride .admCovCollapse uses -- the continuous block cycles fastest --
  # so eta, X and cov_rows stay aligned row for row with the weights.
  if (length(jc$dn)) {
    nq <- nrow(X); ix <- rep(seq_len(nq), times = nl_c)
    ic <- rep(seq_len(nl_c), each = nq)
    X   <- cbind(X[ix, , drop = FALSE],
                 jc$cells[ic, , drop = FALSE])[, jc$nms, drop = FALSE]
    eta <- eta[ix, , drop = FALSE]; colnames(eta) <- jc$pr$eta_names
    Xe  <- Xe[ix, , drop = FALSE]
    Wg  <- Wg[ix] * jc$pcell[ic]
    Wg  <- Wg / sum(Wg)
  }
  # Xe is handed back as the node matrix the omega chain rule differentiates.
  # eta = Xe L' has exactly the form the ordinary grid has, so
  # d(eta[q,])/d(L_ij) = Xe[q,j] * e_i and .adghGrad needs no new branch. What it
  # does NOT carry is the rotation's own dependence on Omega -- that term is the
  # quadrature re-choosing itself, and the integral is the same for any U spanning
  # B's column space, so it vanishes to the accuracy the design is verified to.
  list(eta = eta, X = Xe, cov_rows = X, W = Wg, r = r, m = m, U = U)
}

# Settle everything STRUCTURAL about the joint design, once, and verify it.
#
# Rank, node count and the per-column loading route are fixed here and replayed
# on every refresh. None may be re-derived per call: rank and node count would
# change the NUMBER of design points mid-fit and step the objective, and a route
# is a threshold decision a borderline column could flip. The DIRECTION is the
# only thing that moves, and it has to.
#
# Verification is the same instrument the covariate collapse uses: score the
# reader assignments at the design points against a much larger probe. No solves.
.admJointAdmit <- function(jc, st, L, tol = 5e-3) {
  if (is.null(jc)) return(NULL)
  # A FRESH .admJointCollapse() only. Admission consumes the verification rule
  # (dropped at the end of this function, so it does not ride along on the
  # study), and there is nothing to score a re-admission against.
  if (is.null(jc[["Xv"]])) return(NULL)
  B0 <- .admJointB(jc, st, L)
  if (is.null(B0)) return(NULL)
  # FREEZE the base-point order here, once -- see .admCovCollapse's identical
  # freeze and .admJointDesign's use of jc$i0. Every probe below, and every
  # later refresh, ranks the rows of jc$z0 in this same frozen order.
  jc$i0 <- attr(B0, "at")
  cl_list <- jc$cell_list %||% list(list())
  inv_at <- function(Lk) function(sp, B) {
    if (length(cl_list) == 1L) return(TRUE)
    all(vapply(cl_list[-1L], function(cc) {
      Bk <- .admJointB(jc, sp, Lk, cc, i0 = jc$i0)
      !is.null(Bk) && isTRUE(all.equal(B, Bk, tolerance = 1e-6,
                                       check.attributes = FALSE))
    }, logical(1)))
  }
  # THE RANK CAN MOVE WITH OMEGA, NOT ONLY WITH THE THETAS. B's eta block is
  # t(L) %*% Deta, so an Omega making two initially-collinear eta directions
  # independent raises the rank exactly as a coefficient leaving zero does;
  # probing the thetas alone would freeze a rank the fit can outgrow.
  #
  # ENTRYWISE, exactly as .admCollapseRank treats a theta -- NOT a scaling of
  # L, which can't find the case this is for: an eta whose variance starts at
  # ~0 contributes a row of B that's ~0, and L * 1.1 leaves it ~0. A diagonal
  # is probed UPWARD only (shrinking a variance can only remove a direction),
  # an off-diagonal both ways. Rank only, not the whole nested certificate --
  # eta/stratum invariance is a statement about the model L doesn't change.
  r <- .admCollapseRank(B0, st, jc$struct_names %||% character(0),
                        function(sp) .admJointB(jc, sp, L, i0 = jc$i0),
                        inv_at(L))
  if (is.null(r)) return(NULL)
  for (Lk in .admOmegaProbes(L)) {
    Bk <- .admJointB(jc, st, Lk, i0 = jc$i0)
    # A perturbation that cannot be read at all is SKIPPED, not refused: this
    # is a screen for a rank the fit may reach, not a claim about that Omega.
    if (is.null(Bk)) next
    sk <- tryCatch(svd(Bk), error = function(e) NULL)
    if (!is.null(sk) && length(sk$d)) r <- max(r, .admSvdRank(sk))
  }
  jc$r <- r
  if (!is.finite(jc$r) || jc$r < 1L || jc$r > jc$nl) return(NULL)
  jd <- .admJointDesign(jc, st, L)
  if (is.null(jd)) return(NULL)
  jc$m <- jd$m
  # THE ROTATION MUST NOT DIFFER BETWEEN STRATA. A covariate-by-stratum
  # interaction -- (WT/70)^(b + c*SEX) -- has a direction that changes cell to
  # cell, so one shared design would be right in one cell and wrong in the rest.
  # Re-probe in each and require the same loadings, as .admCovCollapse does.
  # the truth to score against: a large probe in the SAME latent space
  Zv <- jc$Xv[, jc$ne + seq_len(jc$pc), drop = FALSE] %*% jc$Lc
  Ev <- jc$Xv[, seq_len(jc$ne), drop = FALSE] %*% t(L)
  Av <- .admJointCov(jc, Zv)
  nq <- nrow(jd$eta) %/% length(cl_list)
  for (ci in seq_along(cl_list)) {
    cell <- cl_list[[ci]]
    Pv <- .admCovProbeAt(jc$pr, st, Ev, cell, Av)
    if (is.null(Pv)) return(NULL)
    # this cell's slice of the design, and its weights renormalised within it
    ix <- (ci - 1L) * nq + seq_len(nq)
    Wc <- jd$W[ix]; sw <- sum(Wc)
    if (!is.finite(sw) || sw <= 0) return(NULL)
    Wc <- Wc / sw
    Pd <- .admCovProbeAt(jc$pr, st, jd$eta[ix, , drop = FALSE], cell,
                         jd$cov_rows[ix, , drop = FALSE])
    if (is.null(Pd) || ncol(Pd) != ncol(Pv)) return(NULL)
    # WEIGHTED: the reference is a quadrature rule, not a sample, wherever
    # .admJointCollapse could afford one -- see the table there. `Wv` is uniform
    # on the Sobol fallback, which is what mean() was.
    Wv <- jc$Wv %||% rep(1 / nrow(Pv), nrow(Pv))
    if (!.admMomentsMatch(Pv, Pd, Wv, Wc, tol)) return(NULL)
  }
  # The verification rule has done its one job. Nothing downstream reads it --
  # .admJointDesign re-aims from pr/z0/i0 alone -- and jc is stored on the
  # study and serialised to every restart daemon, so it does not travel.
  jc$Xv <- NULL; jc$Wv <- NULL
  jc
}
