wfct <- function(expr)
{
  expr <- deparse(substitute(expr))

  ## find the innermost nls()/nlsLM() call on the stack (before 1.3-1 the
  ## *outermost* call, sys.calls()[[1]], was used, which fails as soon as
  ## nlsLM() is called inside a function, local(), tryCatch(), knitr, ...)
  calls <- sys.calls()
  fname <- function(cl) {
    f <- cl[[1L]]
    if (is.name(f)) as.character(f)
    else if (is.call(f) && as.character(f[[1L]]) %in% c("::", ":::")) as.character(f[[3L]])
    else ""
  }
  hit <- which(vapply(calls, fname, "") %in% c("nlsLM", "nls"))
  if (!length(hit)) stop("'wfct' can only be used inside the 'weights' argument of 'nls' or 'nlsLM'")
  k <- max(hit)
  mc <- match.call(sys.function(k), calls[[k]])
  penv <- sys.frame(sys.parents()[k])          # frame nlsLM() was called from

  ## create new environment
  newEnv <- new.env()

  ## get data and write to newEnv
  DATA <- as.list(eval(mc$data, penv))
  NAMES <- names(DATA)
  for (i in seq_along(DATA)) assign(NAMES[i], DATA[[i]], envir = newEnv)

  ## get parameter, response and predictor names
  formula <- as.formula(eval(mc$formula, penv))
  VARS <- all.vars(formula)
  RESP <- VARS[1]
  RHS <- VARS[-1]
  PRED <- match(RHS, names(DATA))
  PRED <- names(DATA)[na.omit(PRED)]

  ## calculate variances for response values if "error" is in expression
  if (length(grep("error", expr)) > 0) {
    if (length(PRED) != 1L)
      stop("'error' weighting needs exactly one predictor variable in 'data'")
    y <- DATA[[RESP]]
    x <- DATA[[PRED]]
    if (!any(duplicated(x))) stop("No replicates available to calculate error from!")
    ## per-observation SD of the replicates (works for unsorted 'x' as well)
    error <- sqrt(ave(y, x, FUN = function(e) var(e, na.rm = TRUE)))
    assign("error", error, envir = newEnv)
  }

  ## calculate fitted or residual values if "fitted"/"resid" is in expression
  if (length(grep("fitted", expr)) > 0 || length(grep("resid", expr)) > 0) {
    mc2 <- mc
    mc2$weights <- NULL
    MODEL <- eval(mc2, penv)
    assign("fitted", fitted(MODEL), newEnv)
    assign("resid", residuals(MODEL), newEnv)
  }

  ## return evaluation in newEnv: vector of weights
  eval(parse(text = expr), envir = newEnv)
}
