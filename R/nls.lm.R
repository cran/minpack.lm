nls.lm.control <- function(ftol = sqrt(.Machine$double.eps),
                           ptol = sqrt(.Machine$double.eps), gtol = 0,
                           diag = list(), epsfcn = 0, factor = 100,
                           maxfev = integer(), maxiter = 50, nprint = 0)
  list(ftol = ftol, ptol = ptol, gtol = gtol, diag = diag, epsfcn =
       epsfcn, factor = factor, maxfev = maxfev,
       maxiter = maxiter, nprint = nprint)
nls.lm <- function(par, lower=NULL, upper=NULL,fn, jac = NULL, 
       	  control = nls.lm.control(), ...)
{
  fn1  <- function(par) fn(par, ...)
  jac1 <- if (!is.null(jac))
    function(par) jac(par, ...)
  if(is.list(par) && any(lengths(par) != 1L))
    stop("all elements of a list 'par' must be of length 1; use 'unlist(par)'")
  npar <- length(par)
  ## the C code reads 'lower'/'upper' as plain double vectors
  lower <- if(is.null(lower)) rep(-Inf, npar) else as.double(unlist(lower))
  upper <- if(is.null(upper)) rep( Inf, npar) else as.double(unlist(upper))
  if(length(lower) != npar)
    stop("length(lower) must be equal to length(par)")
  if(length(upper) != npar)
    stop("length(upper) must be equal to length(par)")
  ## NA bounds: no bound (as in versions <= 1.2-4, where the C code ignored them)
  lower[is.na(lower)] <- -Inf
  upper[is.na(upper)] <- Inf
  ## lower > upper: versions <= 1.2-4 clamped to 'lower' and then to 'upper',
  ## i.e. the parameter was held at 'upper'; kept, with a warning
  if(any(bad <- lower > upper)) {
    warning("'lower' is larger than 'upper' for parameter(s) ",
            paste(which(bad), collapse = ", "),
            "; these are held at 'upper'", call. = FALSE)
    lower[bad] <- upper[bad]
  }
  ## starting values outside the bounds are moved onto the bounds (silently, as before)
  ctrl <- nls.lm.control()
  if(!missing(control)) {
    control <- as.list(control)
    ctrl[names(control)] <- control
  }
  if(length(ctrl[["maxfev"]]) == 0)
    ctrl[["maxfev"]] <- 100*(length(unlist(par)) + 1) 
  ## finite differences (lmdif): with control element backdiff = TRUE, backward
  ## differences where the forward step would cross 'upper' (otherwise the step
  ## is clamped and the Jacobian column is wrong); default: forward differences,
  ## as <= 1.2-4. (A control element, so that the arguments stay those of 1.2-4.)
  fdupper <- if(isTRUE(ctrl[["backdiff"]])) upper else rep(Inf, npar)
  ctrl[["backdiff"]] <- NULL
  out <- .Call("nls_lm", par, lower, upper, fn1, jac1, ctrl, new.env(),
               as.double(fdupper), PACKAGE = "minpack.lm")
  
  out$hessian <- matrix(out$hessian, nrow = length(unlist(par)))
  
  names(out$par)        <-
    rownames(out$hessian) <-
      colnames(out$hessian) <-
        names(out$diag)       <- names(par)
  out$deviance <- sum(out$fvec^2)
  class(out) <- "nls.lm"
  out
}
print.nls.lm <- function(x, digits = max(3, getOption("digits") - 3), ...)
{
    cat("Nonlinear regression via the Levenberg-Marquardt algorithm\n")

    cat("parameter estimates:", toString(x$par), "\n")
    cat("residual sum-of-squares: ", format(x$deviance, digits = digits),
	"\n", sep = '')
    cat("reason terminated: ", x$message, "\n", sep='')
    invisible(x)
}
deviance.nls.lm <- function(object, ...) object$deviance
coef.nls.lm <- function(object, ...) unlist(object$par)
residuals.nls.lm <- function(object, ...) object$fvec
df.residual.nls.lm <- function(object, ...)
  length(resid(object)) - length(coef(object))
summary.nls.lm <- function (object, ...)
{
    param <- coef(object)
    pnames <- names(param)
    ibb <- chol(object$hessian)
    ih <- chol2inv(ibb)
    p <- length(param)
    rdf <- length(object$fvec) - p 
    resvar <- deviance(object) / rdf
    se <- sqrt(diag(ih) * resvar)
    names(se) <- pnames
    tval <- param/se
    
    param <- cbind(param, se, tval, 2 * pt(abs(tval), rdf, lower.tail = FALSE))
    dimnames(param) <- list(pnames, c("Estimate", "Std. Error", "t value", "Pr(>|t|)"))
    ans <- list(residuals = object$fvec, sigma = sqrt(object$deviance/rdf),
                df = c(p, rdf), cov.unscaled = ih,
                info = object$info, niter = object$niter,
                stopmess = object$message, 
                coefficients = param)
    class(ans) <- "summary.nls.lm"
    ans
}
print.summary.nls.lm <-
  function (x, digits = max(3, getOption("digits") - 3), ...)
            
{
  df <- x$df
  rdf <- df[2]
  cat("\nParameters:\n")
  printCoefmat(x$coefficients, digits = digits, ...)
  cat("\nResidual standard error:",
      format(signif(x$sigma, digits)), "on", rdf, "degrees of freedom\n")
  cat("Number of iterations to termination:", x$niter, "\n")
  cat("Reason for termination:", x$stopmess, "\n")
  invisible(x)
}

vcov.nls.lm <- function(object,...) {
  object$deviance/(length(object$fvec)-length(object$par))*solve(object$hessian)
}

confint.nls.lm <- function(object, parm, level = 0.95, ...) {
  cc <- coef(object)
  if (missing(parm)) parm <- seq_along(cc)
  levs <- c((1-level)/2,0.5+level/2)
  dfval <- (length(object$fvec)-length(object$par))
  tdist <- qt(levs[2],dfval)
  m1 <- outer(sqrt(diag(vcov(object))),c(-1,1))*tdist
  m2 <- sweep(m1,cc,MARGIN=1,"+")
  colnames(m2) <- paste(100*levs,"%",sep="")
  m2[parm,]
}

