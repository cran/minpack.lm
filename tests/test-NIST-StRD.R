## nlsLM() against the 26 NIST StRD nonlinear regression problems
## (lower, average and higher difficulty), from both NIST starting vectors.
source("helpers/expect.R")
source("helpers/nist.R")

files <- nist_files
P <- lapply(files, read_strd)
names(P) <- vapply(P, `[[`, "", "name")

## ---- 0. the parser/model transcription is right ---------------------------
## RSS at the certified parameters must reproduce the certified RSS.
cat("\n== model transcription (RSS at certified values) ==\n")
expect_true(length(P) == 26L, "26 NIST problems found")
for (p in P) {
  e <- c(as.list(p$data), as.list(p$certified))
  r <- eval(p$formula[[2L]], e) - eval(p$formula[[3L]], e)
  ok <- if (p$rss < 1e-20) sum(r^2) < 1e-18 else abs(sum(r^2) - p$rss) / p$rss < 1e-8
  expect_true(ok && nrow(p$data) == p$nobs, paste(p$name, "model and data"))
}

## ---- 1. tight tolerances: every problem, both starts, must be solved --------
## Required accuracy (LRE = correct significant digits):
##   parameters >= 4, certified standard errors >= 3, RSS >= 8.
## Lanczos1 is exact data (certified RSS 1.4e-25): there only RSS < 1e-18.
tight <- nls.lm.control(ftol = 1e-15, ptol = 1e-15, maxiter = 1000, maxfev = 1e5)
cat("\n== certified accuracy, tight control ==\n")
for (p in P) for (s in 1:2) {
  lab <- sprintf("%-10s (%s) start %d", p$name, p$difficulty, s)
  r <- capture(nlsLM(p$formula, data = p$data, start = as.list(p$start[[s]]), control = tight))
  if (!is.null(r$error)) { .report(FALSE, lab, r$error); next }
  f <- r$value
  pn <- names(p$certified)
  lc <- min(LRE(coef(f)[pn], p$certified))
  ls <- min(LRE(summary(f)$coefficients[pn, "Std. Error"], p$certifiedSE))
  lr <- LRE(deviance(f), p$rss)
  ok <- f$convInfo$isConv && lc >= 4 &&
    if (p$name == "Lanczos1") deviance(f) < 1e-18 else (ls >= 3 && lr >= 8)
  .report(ok, sprintf("%s  LRE coef %4.1f  se %4.1f  rss %4.1f", lab, lc, ls, lr),
          if (!ok) c(paste("stopCode", f$convInfo$stopCode), r$warnings))
}

## ---- 2. recommended control: every problem must be solved too --------------
## The settings recommended in ?nls.lm.control (ftol = ptol = 1e-10,
## maxiter = 1000, maxfev = 1000*(p+1)) solve all 52 fits to >= 4 digits.
## (The defaults are kept at their pre-1.3 values for backward compatibility.)
recommended <- function(np) nls.lm.control(ftol = 1e-10, ptol = 1e-10, maxiter = 1000,
                                           maxfev = 1000 * (np + 1))
cat("\n== certified accuracy, recommended control ==\n")
for (p in P) for (s in 1:2) {
  lab <- sprintf("%-10s (%s) start %d", p$name, p$difficulty, s)
  r <- capture(nlsLM(p$formula, data = p$data, start = as.list(p$start[[s]]),
                     control = recommended(length(p$certified))))
  if (!is.null(r$error)) { .report(FALSE, lab, r$error); next }
  f <- r$value
  lc <- min(LRE(coef(f)[names(p$certified)], p$certified))
  .report(f$convInfo$isConv && lc >= 4 && !length(r$warnings),
          sprintf("%s  LRE coef %4.1f  iterations %d", lab, lc, f$convInfo$finIter),
          c(paste("stopCode", f$convInfo$stopCode), r$warnings))
}

## ---- 2b. default control (as before 1.3): no *silent* wrong answers ----------------------
## With the old, loose defaults some hard problems are not solved. That is
## acceptable only if the user is told: either the result is accurate
## (>= 2 digits), or nlsLM signals non-convergence/singularity.
legacy <- function(np) nls.lm.control(ftol = sqrt(.Machine$double.eps),
                                      ptol = sqrt(.Machine$double.eps),
                                      maxiter = 50, maxfev = 100 * (np + 1))
cat("\n== default control: accurate or flagged ==\n")
nUnsolved <- 0L
for (p in P) for (s in 1:2) {
  lab <- sprintf("%-10s start %d", p$name, s)
  r <- capture(nlsLM(p$formula, data = p$data, start = as.list(p$start[[s]]),
                     control = legacy(length(p$certified))))
  if (!is.null(r$error)) { .report(TRUE, paste(lab, "-> error:", r$error)); next }
  f <- r$value
  lc <- min(LRE(coef(f)[names(p$certified)], p$certified))
  if (lc < 4) nUnsolved <- nUnsolved + 1L
  warned <- length(r$warnings) > 0L
  .report(lc >= 2 || warned || !f$convInfo$isConv,
          sprintf("%s  LRE %5.1f  %s", lab, lc,
                  if (warned) "(warned)" else if (!f$convInfo$isConv) "(isConv = FALSE)" else ""))
  if (!f$convInfo$isConv)
    expect_true(warned, paste(lab, "non-convergence is warned"))
}
cat(sprintf("  (old defaults: %d of 52 fits below 4 digits)\n", nUnsolved))

## ---- 3. analytic Jacobian (deriv) gives the certified answer too ------------
cat("\n== jac = \"auto\" with deriv() models ==\n")
for (nm in c("Misra1a", "Thurber", "MGH09", "Eckerle4")) {
  p <- P[[nm]]
  pn <- names(p$certified)
  g <- deriv(p$formula[[3L]], pn, function.arg = c(names(p$data)[-1L], pn))
  fo <- p$formula
  fo[[3L]] <- as.call(c(as.name("g"), lapply(c(names(p$data)[-1L], pn), as.name)))
  environment(fo) <- environment()
  f <- expect_no_error(nlsLM(fo, data = p$data, start = as.list(p$start[[2L]]),
                             control = tight, jac = "auto"),
                       paste(nm, "fits with jac = 'auto'"))
  if (!is.null(f))
    expect_true(min(LRE(coef(f)[pn], p$certified)) >= 4, paste(nm, "jac = 'auto' LRE >= 4"))
}

finish()
