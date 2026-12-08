# Dependence between covariates, for a source given as a model.
#
# A source's moments are generated from its own model, so they hold exactly the
# dependence that model can express and no more. A covariate the model omits
# sits in a random effect, and that random effect is independent of every
# covariate in the model and of the other random effects unless the model's
# omega joins them. The analysis model, integrated over a correlated
# population, does hold the dependence, and the fit then reconciles the two by
# moving the covariate coefficients.
#
# The source's model CARRIES the dependence between an omitted covariate X and
# another covariate Y only when it has a term that absorbed it:
#
#   Y in the source's model   an ESTIMATED coefficient of Y on the parameter X
#                             acts on. The fit that produced the source put
#                             X's slope on Y into that coefficient. A
#                             coefficient the model asserts could absorb
#                             nothing, so the dependence is not carried.
#   Y omitted as well         X and Y act on the same parameter, or on
#                             parameters whose random effects the source's
#                             omega joins.
#
# Carried, the declared correlation is what the source's moments hold and it is
# kept. Not carried, it is set to zero for this source. Measured at the true
# parameters, as the largest relative difference between the source's variances
# and the analysis model's, declared correlation 0.45:
#
#                                              declared   zero
#   CRCL estimated on CL, WT omitted, on V       0.80     4e-5
#   CRCL estimated on CL, WT omitted, on CL      9e-5     1.8
#   WT asserted on CL, CRCL omitted, on CL       0.19     3e-5
#   both omitted, both on CL                     4e-4     0.18
#   both omitted, CL and V, diagonal omega       0.17     2e-5
#   both omitted, CL and V, omega block          2e-5     0.14
#
# WHERE a covariate acts is read from the ANALYSIS model, the only model that
# mentions an omitted covariate. It is the first name on the covariate's path
# that the source's model also assigns and that one of the source's random
# effects reaches: a parameter the two models have in common, at the point
# where the source could have absorbed the covariate. That is found by running
# the parameter block, not by reading its text, so a typical value assigned
# on one line and its random effect on the next are one parameter, and a
# derived quantity such as `ke <- cl / v` is not where weight on `v` acts.
#
# WHAT IS NOT DECIDED is left as declared and reported: a covariate acting on
# a parameter the source's model does not have, a dependence carried for some
# of the parameters only, parameters of which one is computed from the other,
# and a covariate read inside a branch, which the parameter block is not run
# through.

.ADM_DEP_TOL <- 1e-9

# A model's parameter block, ready to be asked what moves.
.admDepModel <- function(ui, cov_dist = NULL) {
  ml <- .admModelLines(ui)
  if (is.null(ml)) return(NULL)
  ok <- ml$is_asgn & vapply(ml$lst, function(e)
    is.call(e) && length(e) == 3L && is.name(e[[2L]]), logical(1))
  lhs <- vapply(ml$lst[ok], function(e) as.character(e[[2L]]), "")
  rd  <- lapply(ml$lst[ok], function(e) all.vars(e[[3L]]))
  nms <- unique(lhs)
  # what each assigned name reads, through every assignment that sets it
  direct <- stats::setNames(lapply(nms, function(n)
    intersect(unique(unlist(rd[lhs == n])), nms)), nms)
  deps <- direct
  repeat {
    grown <- lapply(deps, function(d) unique(c(d, unlist(direct[d]))))
    if (identical(lengths(grown), lengths(deps))) break
    deps <- grown
  }
  list(ui = ui, ml = ml, names = nms, deps = deps, cov_dist = cov_dist,
       base = .admCovNominal(ui, cov_dist))
}

# The value of every assigned name, with covariates, thetas or etas moved.
# Etas ride in with the covariates: .admEvalModelLines() binds those last, so
# they replace the zero it gives every eta.
.admDepValues <- function(dm, cov_at = list(), th_over = list(),
                          eta_at = list()) {
  v <- .admEvalModelLines(dm$ml,
                          c(utils::modifyList(dm$base, cov_at), eta_at), th_over)
  out <- stats::setNames(lapply(v, `[[`, "value"), vapply(v, `[[`, "", "name"))
  out[vapply(out, function(z)
    is.numeric(z) && length(z) == 1L && is.finite(z), logical(1))]
}

.admDepMoved <- function(a, b) {
  nm <- intersect(names(a), names(b))
  nm[vapply(nm, function(n) abs(a[[n]] - b[[n]]) >
              .ADM_DEP_TOL * max(abs(a[[n]]), abs(b[[n]]), 1e-12), logical(1))]
}

# Two values of a covariate to compare the model at.
.admDepCovPoints <- function(dm, cv) {
  sp <- dm$cov_dist[[cv]]
  vl <- suppressWarnings(as.numeric(sp[["values"]]))
  if (length(vl) >= 2L && all(is.finite(vl[1:2]))) return(vl[1:2])
  x0 <- dm$base[[cv]] %||% 1
  c(x0 * 0.9, x0 * 1.07)
}

.admDepBump <- function(dm, th) {
  e <- dm$ml$ini$est[match(th, dm$ml$ini$name)]
  stats::setNames(list(e + 0.25 * max(abs(e), 1)), th)
}

# Names the model moves when covariate `cv` moves. Asked again with each of the
# covariate's coefficients moved, so a coefficient starting at zero still shows
# where its covariate acts.
.admDepMovedByCov <- function(dm, cv) {
  if (!cv %in% names(dm$base)) return(character(0))
  pt <- .admDepCovPoints(dm, cv)
  th <- tryCatch(.admCovCoefThetas(dm$ui, cv, dm$cov_dist),
                 error = function(e) character(0))
  at <- function(x, ov) .admDepValues(dm, stats::setNames(list(x), cv), ov)
  unique(unlist(lapply(c(list(list()), lapply(th, .admDepBump, dm = dm)),
                       function(ov) .admDepMoved(at(pt[1L], ov), at(pt[2L], ov)))))
}

# Names the model moves when an ESTIMATED coefficient of `cv` moves.
.admDepMovedByCoef <- function(dm, cv) {
  if (!cv %in% names(dm$base)) return(character(0))
  th <- tryCatch(.admCovCoefThetas(dm$ui, cv, dm$cov_dist),
                 error = function(e) character(0))
  pt <- .admDepCovPoints(dm, cv)
  unique(unlist(lapply(th, function(t) lapply(pt, function(x) {
    cv_at <- stats::setNames(list(x), cv)
    .admDepMoved(.admDepValues(dm, cv_at),
                 .admDepValues(dm, cv_at, .admDepBump(dm, t)))
  }))))
}

# For each eta, the names it moves; and which etas the model's omega joins.
.admDepEtas <- function(dm) {
  ini <- dm$ml$ini
  et  <- ini[!is.na(ini$neta1), , drop = FALSE]
  dg  <- et[et$neta1 == et$neta2, , drop = FALSE]
  nm  <- dg$name[order(dg$neta1)]
  v0  <- .admDepValues(dm)
  moved <- stats::setNames(lapply(nm, function(e)
    .admDepMoved(v0, .admDepValues(dm, eta_at = stats::setNames(list(0.1), e)))),
    nm)
  joined <- diag(TRUE, length(nm)); dimnames(joined) <- list(nm, nm)
  off <- et[et$neta1 != et$neta2 & (et$est != 0 | !et$fix), , drop = FALSE]
  for (i in seq_len(nrow(off)))
    joined[off$neta1[i], off$neta2[i]] <- joined[off$neta2[i], off$neta1[i]] <- TRUE
  list(moved = moved, joined = joined, down = unique(unlist(moved)))
}

# Of `set`, the names that read no other name in it: where a movement enters.
.admDepFirst <- function(dm, set)
  set[vapply(set, function(n)
    !length(intersect(setdiff(dm$deps[[n]], n), set)), logical(1))]

# Is one of two names computed from the other, in either model?
.admDepRelated <- function(p, q, ...)
  !identical(p, q) && any(vapply(list(...), function(dm)
    q %in% dm$deps[[p]] || p %in% dm$deps[[q]], logical(1)))

# The covariates a source's `subgroup` or dose rule conditions on. Their
# correlations place the other covariates inside the subgroup or the dose
# group, which is a fact about who is in the source and is left as declared.
# A `range` is not among them: it bounds the margin of the patients the
# population describes and selects nobody -- see .admCovEnrol().
.admDepConditioned <- function(s) {
  r <- s[["subgroup"]]
  rn <- if (is.null(r)) character(0)
        else if (is.list(r) && !is.null(names(r))) names(r)
        else tryCatch(.admStudyBandNames(s), error = function(e) character(0))
  union(rn, tryCatch(.admDoseCovs(s[["dose"]]), error = function(e) character(0)))
}

# The dependence a model source's moments hold, pair by pair.
#
# Returns NULL when there is nothing to decide: no model, no analysis model, no
# declared correlation, or no covariate the analysis model reads that the
# source's model omits. Otherwise `population` is the source's population with
# the correlations its model does not carry set to zero, and `pairs` says what
# became of each declared correlation that involves an omitted covariate:
#
#   dropped    not carried by the source's model; set to zero
#   carried    carried by the source's model; used as declared
#   declared   a `subgroup` or dose rule conditions on it; used as declared
#   kept       not decided, for the reason in `why`; used as declared
.admSourceDependence <- function(s, analysis_ui) {
  if (is.null(s[["ui"]]) || is.null(analysis_ui) ||
      is.null(s[["population"]])) return(NULL)
  pop <- tryCatch(.admCovDistCanon(s[["population"]]), error = function(e) NULL)
  R   <- pop[["latentR"]]
  nms <- .admCovSpecNames(pop)
  if (is.null(R) || !isTRUE(pop[["jointOwn"]]) || length(nms) < 2L ||
      !identical(dim(R), c(length(nms), length(nms)))) return(NULL)
  src_covs <- .admAllCovs(s$ui)
  ana_covs <- .admAllCovs(analysis_ui)
  omitted  <- setdiff(intersect(nms, ana_covs), src_covs)
  if (!length(omitted)) return(NULL)
  ij <- which(abs(R) > 1e-12 & upper.tri(R), arr.ind = TRUE)
  ij <- ij[nms[ij[, 1L]] %in% omitted | nms[ij[, 2L]] %in% omitted, , drop = FALSE]
  # the other covariate has to matter to the analysis model as well
  ij <- ij[nms[ij[, 1L]] %in% ana_covs & nms[ij[, 2L]] %in% ana_covs, , drop = FALSE]
  if (!nrow(ij)) return(NULL)

  src <- .admDepModel(s$ui, pop)
  ana <- .admDepModel(analysis_ui, pop)
  if (is.null(src) || is.null(ana)) return(NULL)
  etas <- .admDepEtas(src)
  # parameters the two models have in common, where the source's random
  # effects reach: the only place the source could have absorbed anything
  common <- intersect(intersect(src$names, ana$names), etas$down)
  cond   <- .admDepConditioned(s)

  # Where covariate `cv` acts, or the reason that cannot be said.
  acts <- function(cv) {
    mv <- .admDepMovedByCov(ana, cv)
    p  <- .admDepFirst(ana, intersect(mv, common))
    # every line the covariate enters on has to lead to one of them
    lost <- Filter(function(r) !any(vapply(p, function(q)
      identical(q, r) || r %in% ana$deps[[q]], logical(1))),
      .admDepFirst(ana, mv))
    if (!length(mv) || length(lost))
      return(list(why = paste0(
        cv, " acts on ", if (length(lost)) paste(sQuote(lost), collapse = ", ")
                         else "a parameter",
        ", which this source's model does not have with a random effect")))
    list(at = p)
  }
  on <- function(p) names(etas$moved)[vapply(etas$moved, function(m)
    p %in% m, logical(1))]
  related <- function(P, Q) any(vapply(P, function(p) any(vapply(Q, function(q)
    .admDepRelated(p, q, src, ana), logical(1))), logical(1)))

  decide <- function(a, b) {
    if (any(c(a, b) %in% cond))
      return(c("declared", "a `subgroup` or dose rule of this source conditions on it"))
    if (.admCovInBranch(ana$ml$lst, c(a, b)) ||
        .admCovInBranch(src$ml$lst, intersect(c(a, b), src_covs)))
      return(c("kept", "a model reads one of them inside a branch"))
    x <- if (a %in% omitted) a else b               # an omitted one
    y <- setdiff(c(a, b), x)
    ax <- acts(x)
    if (is.null(ax$at)) return(c("kept", ax$why))
    if (!y %in% omitted) {
      qy <- .admDepFirst(src, intersect(.admDepMovedByCoef(src, y), common))
      if (related(ax$at, qy))
        return(c("kept", paste0(x, " and ", y, " act on parameters of which ",
                                "one is computed from the other")))
      hit <- ax$at %in% qy
      if (all(hit)) return(c("carried", ""))
      if (!any(hit)) return(c("dropped", ""))
      return(c("kept", paste0("this source's model estimates ", y,
                              " on only some of the parameters ", x,
                              " acts on")))
    }
    ay <- acts(y)
    if (is.null(ay$at)) return(c("kept", ay$why))
    if (related(ax$at, ay$at))
      return(c("kept", paste0(x, " and ", y, " act on parameters of which ",
                              "one is computed from the other")))
    lk <- vapply(ax$at, function(p) vapply(ay$at, function(q)
      identical(p, q) || any(etas$joined[on(p), on(q), drop = FALSE]),
      logical(1)), logical(length(ay$at)))
    if (all(lk)) return(c("carried", ""))
    if (!any(lk)) return(c("dropped", ""))
    c("kept", paste0(x, " and ", y, " share only some of their parameters"))
  }

  res <- t(vapply(seq_len(nrow(ij)), function(k)
    decide(nms[ij[k, 1L]], nms[ij[k, 2L]]), character(2)))
  pairs <- data.frame(a = nms[ij[, 1L]], b = nms[ij[, 2L]], cor = R[ij],
                      action = res[, 1L], why = res[, 2L],
                      stringsAsFactors = FALSE)
  drop <- pairs$action == "dropped"
  if (any(drop)) {
    R2 <- R
    R2[ij[drop, , drop = FALSE]] <- 0
    R2[ij[drop, 2:1, drop = FALSE]] <- 0
    if (is.null(tryCatch(chol(R2), error = function(e) NULL))) {
      pairs$action[drop] <- "kept"
      pairs$why[drop] <- paste0("without it the remaining correlations ",
                                "describe no distribution")
    } else {
      pop[["latentR"]] <- R2
      pop <- .admCovRecanon(pop)
    }
  }
  list(population = if (any(pairs$action == "dropped")) pop else s[["population"]],
       pairs = pairs)
}

# One line per source for what was decided, in the words print() and the fit use.
.admDepLines <- function(deps, action, why = FALSE) {
  unlist(lapply(names(deps), function(nm) {
    p <- deps[[nm]]
    p <- p[p$action == action, , drop = FALSE]
    if (!nrow(p)) return(NULL)
    paste0(nm, ": ", paste(sprintf("%s-%s (%.2f%s)", p$a, p$b, p$cor,
                                   if (why) paste0("; ", p$why) else ""),
                           collapse = ", "))
  }))
}

.admDepReport <- function(deps) {
  deps <- Filter(Negate(is.null), deps)
  if (!length(deps)) return(invisible(NULL))
  dr <- .admDepLines(deps, "dropped")
  dc <- .admDepLines(deps, "declared")
  if (length(dr) || length(dc))
    message("admixr2: a covariate that a source's model omits is integrated ",
            "independently of the covariates whose dependence on it that ",
            "model cannot carry.",
            if (length(dr))
              paste0(" Declared correlations set to zero for the source: ",
                     paste(dr, collapse = "; "), "."),
            if (length(dc))
              paste0(" Used as declared, because a `subgroup` or dose rule of ",
                     "the source conditions on one of the two covariates: ",
                     paste(dc, collapse = "; "), "."))
  kp <- .admDepLines(deps, "kept", why = TRUE)
  if (length(kp))
    warning("admixr2: a declared correlation with a covariate that a source's ",
            "model omits was kept, without knowing that the model carries it: ",
            paste(kp, collapse = "; "), ". If it does not, the covariate ",
            "effects are biased; set that correlation to zero in the source's ",
            "`population`.", call. = FALSE)
  invisible(NULL)
}
