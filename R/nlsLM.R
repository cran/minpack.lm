## Internal copy of stats:::nlsModel (stats is not allowed via ':::' on CRAN).
## Changes vs. 1.2-4:
##  * 'singular.ok': nlsLM() builds the model *after* nls.lm() has converged,
##    so a singular gradient here refers to the final, not the initial,
##    estimates. With singular.ok = TRUE this is a warning instead of an error.
##  * 'upper' is honoured for the finite-difference direction (backward
##    differences at an active upper bound), as in stats::nlsModel.
##  * 'scaleOffset' in conv(), as in R >= 4.1.0, so that conv() is not NaN for
##    zero-residual fits (needed by profile()/confint()).
## nlsModel keeps the arguments of 1.2-4; .nlsModel adds 'scaleOffset' and
## 'singular.ok' (as in stats:::nlsModel since R 4.1.0)
nlsModel <- function (form, data, start, wts, upper = NULL)
  .nlsModel(form, data, start, wts, upper = upper)

.nlsModel <- function (form, data, start, wts, upper = NULL, scaleOffset = 0,
                       singular.ok = FALSE)
{
    thisEnv <- environment()
    env <- new.env(hash = TRUE, parent = environment(form))
    for (i in names(data)) assign(i, data[[i]], envir = env)
    ind <- as.list(start)
    parLength <- 0
    for (i in names(ind)) {
        temp <- start[[i]]
        storage.mode(temp) <- "double"
        assign(i, temp, envir = env)
        ind[[i]] <- parLength + seq_along(start[[i]])
        parLength <- parLength + length(start[[i]])
    }
    getPars.noVarying <- function() unlist(setNames(lapply(names(ind),
        get, envir = env), names(ind)))
    getPars <- getPars.noVarying
    internalPars <- getPars()
    if (!is.null(upper)) upper <- rep_len(as.double(upper), parLength)
    useParams <- rep(TRUE, parLength)
    lhs <- eval(form[[2L]], envir = env)
    rhs <- eval(form[[3L]], envir = env)
    .swts <- if (!missing(wts) && length(wts)) sqrt(wts) else rep_len(1, length(rhs))
    assign(".swts", .swts, envir = env)
    resid <- .swts * (lhs - rhs)
    dev <- sum(resid^2)
    if (is.null(attr(rhs, "gradient"))) {
        getRHS.noVarying <- function() {
            if (is.null(upper))
                numericDeriv(form[[3L]], names(ind), env)
            else numericDeriv(form[[3L]], names(ind), env,
                              -1 + 2 * (internalPars < upper))
        }
        getRHS <- getRHS.noVarying
        rhs <- getRHS()
    }
    else {
        getRHS.noVarying <- function() eval(form[[3L]], envir = env)
        getRHS <- getRHS.noVarying
    }
    dimGrad <- dim(attr(rhs, "gradient"))
    marg <- length(dimGrad)
    if (marg > 0L) {
        gradSetArgs <- vector("list", marg + 1L)
        for (i in 2L:marg) gradSetArgs[[i]] <- rep(TRUE, dimGrad[i - 1])
        useParams <- rep(TRUE, dimGrad[marg])
    }
    else {
        gradSetArgs <- vector("list", 2L)
        useParams <- rep(TRUE, length(attr(rhs, "gradient")))
    }
    npar <- length(useParams)
    gradSetArgs[[1L]] <- (~attr(ans, "gradient"))[[2L]]
    gradCall <- switch(length(gradSetArgs) - 1L,
        call("[", gradSetArgs[[1L]], gradSetArgs[[2L]], drop = FALSE),
        call("[", gradSetArgs[[1L]], gradSetArgs[[2L]], gradSetArgs[[2L]], drop = FALSE),
        call("[", gradSetArgs[[1L]], gradSetArgs[[2L]], gradSetArgs[[2L]],
             gradSetArgs[[3L]], drop = FALSE),
        call("[", gradSetArgs[[1L]], gradSetArgs[[2L]], gradSetArgs[[2L]],
             gradSetArgs[[3L]], gradSetArgs[[4L]], drop = FALSE))
    getRHS.varying <- function() {
        ans <- getRHS.noVarying()
        attr(ans, "gradient") <- eval(gradCall)
        ans
    }
    QR <- qr(.swts * attr(rhs, "gradient"))
    qrDim <- min(dim(QR$qr))
    if (QR$rank < qrDim) {
        if (singular.ok)
            warning("singular gradient matrix at the parameter estimates returned by 'nls.lm':\n",
                    "  the model is not (locally) identifiable at the solution, e.g. because a\n",
                    "  parameter is at a bound or a model term vanished. Standard errors, vcov(),\n",
                    "  confint() and profile() are unreliable.", call. = FALSE)
        else stop("singular gradient matrix at initial parameter estimates")
    }
    scaleOffset <- if (length(scaleOffset) && scaleOffset)
                       (length(resid) - npar) * scaleOffset^2 else 0
    getPars.varying <- function() unlist(setNames(lapply(names(ind),
        get, envir = env), names(ind)))[useParams]
    setPars.noVarying <- function(newPars) {
        assign("internalPars", newPars, envir = thisEnv)
        for (i in names(ind)) assign(i, unname(newPars[ind[[i]]]), envir = env)
    }
    setPars.varying <- function(newPars) {
        internalPars[useParams] <- newPars
        for (i in names(ind)) assign(i, unname(internalPars[ind[[i]]]), envir = env)
    }
    setPars <- setPars.noVarying
    on.exit(remove(i, data, parLength, start, temp, m))
    m <- list(resid = function() resid, fitted = function() rhs,
        formula = function() form, deviance = function() dev,
        lhs = function() lhs, gradient = function() .swts * attr(rhs, "gradient"),
        conv = function() {
            if (npar == 0) return(0)
            rr <- qr.qty(QR, c(resid))
            num <- sum(rr[1L:npar]^2)
            den <- scaleOffset + sum(rr[-(1L:npar)]^2)
            ## exact (zero-residual) fit -> 0, i.e. converged. The residuals
            ## are then zero only up to rounding, which is platform dependent
            ## (e.g. FMA on arm64 gives ~1e-15, not 0), and num/den is a
            ## ratio of rounding errors: compare with the scale of the data.
            rtol <- 64 * .Machine$double.eps *
                sqrt(sum((.swts * lhs)^2) + sum((.swts * rhs)^2))
            if (sqrt(num + den - scaleOffset) <= rtol) return(0)
            sqrt(num / den)
        },
        incr = function() qr.coef(QR, resid),
        setVarying = function(vary = rep(TRUE, length(useParams))) {
            assign("useParams", if (is.character(vary)) {
                temp <- logical(length(useParams))
                temp[unlist(ind[vary])] <- TRUE
                temp
            } else if (is.logical(vary) && length(vary) != length(useParams))
                stop("setVarying : 'vary' length must match length of parameters")
            else vary, envir = thisEnv)
            gradCall[[length(gradCall) - 1L]] <<- useParams
            if (all(useParams)) {
                assign("setPars", setPars.noVarying, envir = thisEnv)
                assign("getPars", getPars.noVarying, envir = thisEnv)
                assign("getRHS", getRHS.noVarying, envir = thisEnv)
                assign("npar", length(useParams), envir = thisEnv)
            } else {
                assign("setPars", setPars.varying, envir = thisEnv)
                assign("getPars", getPars.varying, envir = thisEnv)
                assign("getRHS", getRHS.varying, envir = thisEnv)
                assign("npar", length(seq_along(useParams)[useParams]), envir = thisEnv)
            }
        },
        setPars = function(newPars) {
            setPars(newPars)
            assign("resid", .swts * (lhs - assign("rhs", getRHS(), envir = thisEnv)),
                   envir = thisEnv)
            assign("dev", sum(resid^2), envir = thisEnv)
            assign("QR", qr(.swts * attr(rhs, "gradient")), envir = thisEnv)
            return(QR$rank < min(dim(QR$qr)))
        },
        getPars = function() getPars(), getAllPars = function() getPars(),
        getEnv = function() env,
        trace = function() {
            cat(format(dev), ": ", format(getPars()))
            cat("\n")
        },
        Rmat = function() qr.R(QR),
        predict = function(newdata = list(), qr = FALSE)
            eval(form[[3L]], as.list(newdata), env))
    class(m) <- "nlsModel"
    m
}

## Expand 'lower'/'upper' to one value per (flattened) parameter.
## Named vectors/lists are matched by name to 'start' (any order, and only the
## constrained parameters need to be given); unnamed ones are recycled as in nls().
.fixupBound <- function(lim, start, default)
{
    if (is.null(lim)) return(NULL)
    plen <- lengths(start)
    np <- sum(plen)
    nm <- names(lim)
    ## names are matched to 'start' only if they all name parameters; other
    ## names are ignored and the bounds are used by position (as <= 1.2-4)
    if (!is.null(nm) && all(nzchar(nm)) && all(nm %in% names(start)) && !anyDuplicated(nm)) {
        lim <- as.list(lim)
        out <- lapply(names(start), function(p)
            if (p %in% nm) rep_len(as.double(lim[[p]]), plen[[p]]) else rep(default, plen[[p]]))
        return(unlist(out, use.names = FALSE))
    }
    lim <- as.double(unlist(lim))
    if (length(lim) == 1L) return(rep_len(lim, np))
    if (length(lim) != np)
        stop(sprintf("bounds must have length 1 or %d (the number of parameters), not %d",
                     np, length(lim)))
    lim
}

nlsLM <- function (formula, data = parent.frame(), start, jac = NULL,
                   algorithm = "LM", control = nls.lm.control(),
                   lower = NULL, upper = NULL, trace = FALSE, subset, weights,
                   na.action, model = FALSE, ...)
{
  formula <- as.formula(formula)
  ## control elements (not arguments, so that the arguments stay those of 1.2-4):
  ## legacy = TRUE (default): results and object as in 1.2-4; FALSE: refined
  ## bounded fits, backward differences, finTol, dataClasses, atBound;
  ## fixAtBound = TRUE (implies legacy = FALSE): parameters on bounds fixed for inference
  legacy <- if (is.null(control[["legacy"]])) TRUE else isTRUE(control[["legacy"]])
  fixAtBound <- isTRUE(control[["fixAtBound"]])
  exact <- !legacy || fixAtBound
  if (!is.list(data) && !is.environment(data))
    stop("'data' must be a list or an environment")
  if (...length())
    warning("extra arguments in '...' are ignored: ",
            paste(sQuote(names(list(...))), collapse = ", "))
  mf <- match.call()
  varNames <- all.vars(formula)

  if (length(formula) == 2L) {
    formula[[3L]] <- formula[[2L]]
    formula[[2L]] <- 0
  }

  form2 <- formula
  form2[[2L]] <- 0
  varNamesRHS <- all.vars(form2)
  mWeights <- missing(weights)

  ## keep the user's control for the returned call (update()); trace = TRUE
  ## only switches on printing for this fit
  ctrlUser <- control
  if (trace) control$nprint <- 1

  pnames <- if (missing(start)) {
    if (!is.null(attr(data, "parameters"))) {
      names(attr(data, "parameters"))
    }
    else {
      cll <- formula[[length(formula)]]
      func <- get(as.character(cll[[1L]]))
      if (!is.null(pn <- attr(func, "pnames")))
        as.character(as.list(match.call(func, call = cll))[-1L][pn])
    }
  } else names(start)

  env <- environment(formula)
  if (is.null(env)) env <- parent.frame()
  if (length(pnames)) varNames <- varNames[is.na(match(varNames, pnames))]
  lenVar <- function(var) tryCatch(length(eval(as.name(var), data, env)),
                                   error = function(e) -1)

  if (length(varNames)) {
    n <- sapply(varNames, lenVar)
    if (any(not.there <- n == -1)) {
      nnn <- names(n[not.there])
      if (missing(start)) {
        warning("No starting values specified for some parameters.\n",
                "Initializing ", paste(sQuote(nnn), collapse = ", "),
                " to '1.'.\n", "Consider specifying 'start' or using a selfStart model")
        start <- as.list(rep(1, length(nnn)))
        names(start) <- nnn
        varNames <- varNames[i <- is.na(match(varNames, nnn))]
        n <- n[i]
      }
      else stop("parameters without starting value in 'data': ", paste(nnn, collapse = ", "))
    }
  } else {
    if (length(pnames) && any((np <- sapply(pnames, lenVar)) == -1)) {
      message("fitting parameters ", paste(sQuote(pnames[np == -1]), collapse = ", "),
              " without any variables")
      n <- integer()
    } else stop("no parameters to fit")
  }

  respLength <- length(eval(formula[[2L]], data, env))
  naAction <- NULL
  dataClasses <- NULL

  if (length(n) > 0L) {
    varIndex <- n %% respLength == 0
    if (is.list(data) && diff(range(n[names(n) %in% names(data)])) > 0) {
      mf <- data
      if (!missing(subset)) warning("argument 'subset' will be ignored")
      if (!missing(na.action)) warning("argument 'na.action' will be ignored")
      if (missing(start)) start <- getInitial(formula, mf)
      startEnv <- new.env(hash = FALSE, parent = environment(formula))
      for (i in names(start)) assign(i, start[[i]], envir = startEnv)
      rhs <- eval(formula[[3L]], data, startEnv)
      n <- NROW(rhs)
      wts <- if (mWeights) rep(1, n) else eval(substitute(weights), data, environment(formula))
    } else {
      ## only pass arguments that model.frame() understands; before, 'jac',
      ## and anything in '...' ended up as (invalid) model frame variables
      mf <- mf[c(1L, match(c("data", "subset", "weights", "na.action"), names(mf), 0L))]
      mf$formula <- as.formula(paste("~", paste(varNames[varIndex], collapse = "+")),
                               env = environment(formula))
      mf[[1L]] <- quote(stats::model.frame)
      mf <- eval.parent(mf)
      n <- nrow(mf)
      naAction <- attr(mf, "na.action")
      dataClasses <- attr(attr(mf, "terms"), "dataClasses")
      mf <- as.list(mf)
      wts <- if (!mWeights) model.weights(mf) else rep(1, n)
    }
    if (any(wts < 0 | is.na(wts))) stop("missing or negative weights not allowed")
  } else {
    varIndex <- logical()
    mf <- list(0)
    wts <- numeric()
  }

  if (missing(start)) start <- getInitial(formula, mf)
  for (var in varNames[!varIndex]) mf[[var]] <- eval(as.name(var), data, env)
  varNamesRHS <- varNamesRHS[varNamesRHS %in% varNames[varIndex]]
  mfData <- mf                                 # model frame without parameters

  ## ---- set up the residual function for nls.lm ---------------------------
  start <- as.list(start)
  pind <- split(seq_len(sum(lengths(start))), rep(seq_along(start), lengths(start)))
  names(pind) <- names(start)
  vecPar <- any(lengths(start) != 1L)
  ## nls.lm() handles only scalar parameters (list or numeric vector);
  ## flatten vector-valued parameters such as 'Vm[state]'
  par0 <- if (vecPar) unlist(start) else start
  lower <- .fixupBound(lower, start, -Inf)
  upper <- .fixupBound(upper, start, Inf)
  ## as in nls.lm(): NA = no bound; lower > upper holds the parameter at 'upper'
  if (!is.null(lower)) lower[is.na(lower)] <- -Inf
  if (!is.null(upper)) upper[is.na(upper)] <- Inf
  if (!is.null(lower) && !is.null(upper) && any(bad <- lower > upper)) {
    warning("'lower' is larger than 'upper' for ",
            paste(sQuote(names(unlist(start))[bad]), collapse = ", "),
            "; held at 'upper'", call. = FALSE)
    lower[bad] <- upper[bad]
  }

  mf <- c(mf, start)
  lhs <- eval(formula[[2L]], envir = mf, enclos = env)
  .swts <- if (length(wts)) sqrt(wts) else 1
  setP <- function(par) {
    par <- unlist(par, use.names = FALSE)
    for (p in names(pind)) mf[[p]] <<- par[pind[[p]]]
  }
  FCT <- function(par) {
    setP(par)
    rhs <- eval(formula[[3L]], envir = mf, enclos = env)
    .swts * (lhs - rhs)
  }

  ## optional analytic Jacobian from a 'gradient' attribute (selfStart, deriv())
  if (identical(jac, "auto")) {
    jac <- NULL
    rhs0 <- eval(formula[[3L]], envir = mf, enclos = env)
    G <- attr(rhs0, "gradient")
    flat <- names(unlist(start))
    if (is.matrix(G) && !vecPar && !is.null(colnames(G)) &&
        setequal(colnames(G), names(start)) && nrow(G) == length(rhs0)) {
      jac <- function(par) {
        setP(par)
        G <- attr(eval(formula[[3L]], envir = mf, enclos = env), "gradient")
        -.swts * G[, flat, drop = FALSE]
      }
    } else warning("jac = \"auto\": model has no usable 'gradient' attribute; ",
                   "using finite differences")
  }

  ctrlLM <- as.list(control)
  ctrlLM$legacy <- NULL; ctrlLM$fixAtBound <- NULL; ctrlLM$backdiff <- exact
  NLS <- nls.lm(par = par0, fn = FCT, jac = jac, control = ctrlLM,
                lower = lower, upper = upper)
  parHat <- unname(unlist(NLS$par))

  ## ---- active-set refinement for bounded fits ----------------------------
  ## nls.lm enforces bounds by clamping. When a parameter is clamped, the LM
  ## step of the *other* parameters is computed as if it could still move, and
  ## the iteration can stop (ftol/ptol) before the free parameters are optimal.
  ## Fix: re-optimise the free parameters with the pinned ones held at their
  ## bounds; pin newly bounded parameters; release a pinned parameter if the
  ## gradient of the RSS points into the feasible region (KKT check).
  if (exact && (!is.null(lower) || !is.null(upper))) {
    np <- length(parHat)
    lo <- if (is.null(lower)) rep(-Inf, np) else lower
    up <- if (is.null(upper)) rep(Inf, np) else upper
    onBound <- function(p) (is.finite(lo) & p <= lo + 4 * .Machine$double.eps * abs(lo)) |
                           (is.finite(up) & p >= up - 4 * .Machine$double.eps * abs(up))
    asPar <- function(p) if (is.list(par0)) setNames(as.list(p), names(par0)) else setNames(p, names(par0))
    rss <- function(p) sum(FCT(asPar(p))^2)
    ## inward one-sided derivative of the RSS for parameter j
    dInward <- function(p, j) {
      h <- 1e-7 * max(abs(p[j]), 1e-7)
      q <- p; q[j] <- if (is.finite(lo[j]) && p[j] <= lo[j] + 4 * .Machine$double.eps * abs(lo[j])) p[j] + h else p[j] - h
      (rss(q) - rss(p)) / h
    }
    active <- onBound(parHat)
    totIter <- NLS$niter
    for (pass in seq_len(2L * np + 1L)) {
      if (!any(active)) break
      free <- !active
      if (any(free)) {
        full <- parHat
        FCTred <- function(pf) { full[free] <- unlist(pf, use.names = FALSE); FCT(asPar(full)) }
        jacRed <- if (is.function(jac)) function(pf) {
          full[free] <- unlist(pf, use.names = FALSE)
          matrix(jac(asPar(full)), ncol = np)[, free, drop = FALSE]
        }
        red <- nls.lm(par = setNames(parHat[free], names(unlist(par0))[free]), fn = FCTred,
                      jac = jacRed, control = ctrlLM, lower = lo[free], upper = up[free])
        parHat[free] <- unname(unlist(red$par))
        totIter <- totIter + red$niter
        NLS$info <- red$info; NLS$message <- red$message
      }
      newly <- free & onBound(parHat)
      if (any(newly)) { active <- active | newly; next }
      ## release pinned parameters whose inward derivative decreases the RSS
      g <- vapply(which(active), function(j) dInward(parHat, j), 0)
      scale <- max(rss(parHat), .Machine$double.eps)
      rel <- which(active)[g < -1e-6 * scale]
      if (!length(rel)) break
      active[rel[which.min(g[match(rel, which(active))])]] <- FALSE
    }
    NLS$niter <- totIter
    FCT(asPar(parHat))                         # leave 'mf' at the solution
  }
  start <- lapply(pind, function(i) parHat[i])

  ## ---- convergence info; nls.lm already warns for info < 1 --------------
  ## (no warning for info 5-8, as in versions <= 1.2-4: see convInfo$isConv)
  isConv <- NLS$info %in% 1:4

  ## ---- pass optimized parameters to 'nlsModel' ---------------------------
  ## a singular gradient here is at the *solution*: warn, don't fail the fit
  ctrlNls <- nls.control()
  ctrlCall <- c(as.list(ctrlUser), ctrlNls[setdiff(names(ctrlNls), names(ctrlUser))])
  singMsg <- NULL
  m <- withCallingHandlers(
    .nlsModel(formula, mfData, start, wts, upper = if (exact) upper,
             scaleOffset = ctrlCall$scaleOffset, singular.ok = TRUE),
    warning = function(w) {
      if (grepl("singular gradient", conditionMessage(w))) {
        singMsg <<- conditionMessage(w); invokeRestart("muffleWarning")
      }
    })

  ## ---- parameters at active bounds --------------------------------------
  ## nls.lm clamps parameters onto the bounds, so a pinned parameter equals
  ## its bound exactly. They are reported in 'atBound'; with fixAtBound = TRUE
  ## they are treated as fixed for inference (class "nlsLM"), otherwise the
  ## inference is that of 1.2-4 (as if all parameters were free).
  atBound <- NULL
  freeFit <- NULL
  if (!is.null(lower) || !is.null(upper)) {
    np <- length(parHat)
    lo <- if (is.null(lower)) rep(-Inf, np) else lower
    up <- if (is.null(upper)) rep(Inf, np) else upper
    eps <- 4 * .Machine$double.eps
    atLo <- is.finite(lo) & parHat <= lo + eps * abs(lo)
    atUp <- is.finite(up) & parHat >= up - eps * abs(up)
    atBound <- ifelse(atLo, "lower", ifelse(atUp, "upper", ""))
    names(atBound) <- names(unlist(start))
    pinned <- atBound != ""
    if (isTRUE(fixAtBound) && any(pinned)) {
      if (vecPar) {
        warning("parameters at bounds (", paste(names(atBound)[pinned], collapse = ", "),
                "): standard errors are not adjusted for vector-valued parameters",
                call. = FALSE)
      } else {
        fixedVals <- as.list(parHat[pinned]); names(fixedVals) <- names(start)[pinned]
        free <- !pinned
        redForm <- formula
        redForm[[3L]] <- do.call("substitute", list(formula[[3L]], fixedVals))
        redForm[[2L]] <- do.call("substitute", list(formula[[2L]], fixedVals))
        if (any(free)) {
          redSing <- NULL
          mFree <- withCallingHandlers(
            .nlsModel(redForm, mfData, start[free], wts, upper = up[free],
                     scaleOffset = ctrlCall$scaleOffset, singular.ok = TRUE),
            warning = function(w) {
              if (grepl("singular gradient", conditionMessage(w))) {
                redSing <<- conditionMessage(w); invokeRestart("muffleWarning")
              }
            })
          ## the reduced model can be singular although the full one is not
          if (is.null(singMsg)) singMsg <- redSing
          redCall <- match.call()
          redCall$formula <- redForm
          redCall$start <- start[free]
          redCall$lower <- lo[free]
          redCall$upper <- up[free]
          redCall$algorithm <- algorithm
          redCall$control <- ctrlCall
          redCall$trace <- FALSE
          redCall$jac <- NULL
          freeFit <- list(m = mFree, convInfo = list(isConv = isConv, finIter = NLS$niter,
                            finTol = mFree$conv(), stopCode = NLS$info, stopMessage = NLS$message),
                          data = substitute(data), call = redCall, na.action = naAction,
                          dataClasses = dataClasses[varNamesRHS], control = ctrlUser)
          if (!mWeights) freeFit$weights <- wts
          class(freeFit) <- "nls"
        }
      }
    }
  }
  ## a singular gradient at the solution is an error, as in versions <= 1.2-4
  ## (packages rely on it to detect fits that failed), also for bounded fits
  if (!is.null(singMsg))
    stop("singular gradient matrix at initial parameter estimates")   # message of <= 1.2-4, matched by packages

  convInfo <- list(isConv = isConv, finIter = NLS$niter,
                   finTol = if (exact) m$conv()
                            else nls.lm.control()$ftol,   # as <= 1.2-4
                   stopCode = NLS$info, stopMessage = NLS$message)
  nls.out <- list(m = m, convInfo = convInfo, data = substitute(data),
                  call = match.call())

  ## The call is used by profile.nls() (via C_nls_iter, needing nls.control()
  ## elements) *and* by update() (needing the nls.lm.control() elements):
  ## store the union, evaluated, so both work and the user's control survives.
  nls.out$call$algorithm <- algorithm
  nls.out$call$control <- ctrlCall
  nls.out$call$trace <- isTRUE(as.logical(trace))
  nls.out$call$lower <- lower
  nls.out$call$upper <- upper
  nls.out$na.action <- naAction
  ## dataClasses: not stored by default (as <= 1.2-4, where it was always NULL)
  if (exact) nls.out$dataClasses <- dataClasses[varNamesRHS]
  if (model) nls.out$model <- mfData
  if (!mWeights) nls.out$weights <- wts
  nls.out$control <- ctrlUser
  class(nls.out) <- "nls"
  if (exact && !is.null(atBound)) nls.out$atBound <- atBound
  if (isTRUE(fixAtBound) && !is.null(atBound) && any(atBound != "") && !vecPar) {
    nls.out$freeFit <- freeFit        # NULL if all parameters are pinned
    ## convergence criterion of the problem actually solved (free parameters)
    nls.out$convInfo$finTol <- if (is.null(freeFit)) 0 else freeFit$convInfo$finTol
    class(nls.out) <- c("nlsLM", "nls")
  }
  nls.out
}

## ---------------------------------------------------------------------------
## Methods for fits with parameters at active bounds (class c("nlsLM", "nls")).
## Pinned parameters are treated as known constants: they get no standard
## error and do not count as estimated parameters (df, sigma, logLik).
## Everything else (coef, fitted, residuals, predict, ...) uses the "nls" methods.

.pinned <- function(object) object$atBound != ""

.boundNote <- function(object) {
  ab <- object$atBound[.pinned(object)]
  paste0("Parameter(s) at bound, treated as fixed: ",
         paste0(names(ab), " (", ab, ")", collapse = ", "))
}

print.nlsLM <- function(x, ...) {
  NextMethod()
  cat(.boundNote(x), "\n")
  invisible(x)
}

vcov.nlsLM <- function(object, ...) {
  cf <- coef(object)
  V <- matrix(NA_real_, length(cf), length(cf), dimnames = list(names(cf), names(cf)))
  if (!is.null(object$freeFit)) {
    Vf <- vcov(object$freeFit)
    V[rownames(Vf), colnames(Vf)] <- Vf
  }
  V
}

df.residual.nlsLM <- function(object, ...) {
  if (!is.null(object$freeFit)) return(df.residual(object$freeFit))
  w <- object$weights
  if (!is.null(w)) sum(w != 0) else length(object$m$resid())
}

logLik.nlsLM <- function(object, REML = FALSE, ...) {
  if (!is.null(object$freeFit)) return(logLik(object$freeFit, REML = REML, ...))
  object$freeFit <- NULL
  ll <- NextMethod()
  attr(ll, "df") <- 1L                 # only sigma is estimated
  ll
}

summary.nlsLM <- function(object, correlation = FALSE, symbolic.cor = FALSE, ...) {
  cf <- coef(object)
  pn <- names(cf)
  ff <- object$freeFit
  if (!is.null(ff)) {
    ans <- summary(ff, correlation = correlation, symbolic.cor = symbolic.cor, ...)
  } else {
    r <- object$m$resid()
    n <- if (!is.null(object$weights)) sum(object$weights > 0) else length(r)
    ans <- list(residuals = r, sigma = sqrt(sum(r^2) / n), df = c(0L, n),
                cov.unscaled = matrix(numeric(), 0, 0), convInfo = object$convInfo,
                control = object$control, na.action = object$na.action)
  }
  tab <- matrix(NA_real_, length(cf), 4L,
                dimnames = list(pn, c("Estimate", "Std. Error", "t value", "Pr(>|t|)")))
  tab[, 1L] <- cf
  if (!is.null(ff)) tab[rownames(ans$coefficients), ] <- ans$coefficients
  pad <- function(M) {
    P <- matrix(NA_real_, length(pn), length(pn), dimnames = list(pn, pn))
    if (length(M)) P[rownames(M), colnames(M)] <- M
    P
  }
  ans$cov.unscaled <- pad(ans$cov.unscaled)
  if (correlation) {
    ans$correlation <- pad(ans$correlation)
    if (!is.null(ff)) diag(ans$correlation) <- 1
  }
  ans$coefficients <- ans$parameters <- tab
  ans$formula <- formula(object)
  ans$call <- object$call
  ans$convInfo <- object$convInfo
  ans$atBound <- object$atBound
  class(ans) <- c("summary.nlsLM", "summary.nls")
  ans
}

print.summary.nlsLM <- function(x, ...) {
  NextMethod()
  cat(.boundNote(x), "\n")
  invisible(x)
}

confint.nlsLM <- function(object, parm, level = 0.95, ...) {
  pn <- names(coef(object))
  if (missing(parm)) parm <- pn
  if (is.numeric(parm)) parm <- pn[parm]
  a <- (1 - level) / 2
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3), "%")
  ci <- matrix(NA_real_, length(parm), 2L, dimnames = list(parm, pct))
  free <- parm[!.pinned(object)[parm]]
  if (length(free) && !is.null(object$freeFit)) {
    cf <- confint(object$freeFit, parm = free, level = level, ...)
    ci[free, ] <- matrix(cf, ncol = 2L)
  }
  if (any(.pinned(object)[parm]))
    message("No interval for parameter(s) at bound: ",
            paste(parm[.pinned(object)[parm]], collapse = ", "))
  ci
}

profile.nlsLM <- function(fitted, ...) {
  if (is.null(fitted$freeFit)) stop("all parameters are at bounds; nothing to profile")
  profile(fitted$freeFit, ...)
}

hatvalues.nlsLM <- function(model, ...) {
  if (is.null(model$freeFit)) return(rep(0, length(model$m$resid())))
  hatvalues(model$freeFit, ...)
}
