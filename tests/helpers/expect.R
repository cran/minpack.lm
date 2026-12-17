## Minimal, dependency-free expectations for the tests in this directory.
## Each tests/*.R file is run in its own R session with tests/ as working
## directory, so test files start with  source("helpers/expect.R").

suppressPackageStartupMessages(library(minpack.lm))

.nfail <- 0L
.ntest <- 0L

.report <- function(ok, label, msg = NULL) {
  .ntest <<- .ntest + 1L
  if (isTRUE(ok)) {
    cat("  ok  ", label, "\n")
  } else {
    .nfail <<- .nfail + 1L
    cat("  FAIL", label, if (length(msg)) paste0("\n        ", paste(msg, collapse = "\n        ")), "\n")
  }
  invisible(ok)
}

expect_true <- function(x, label = deparse(substitute(x))[1])
  .report(isTRUE(x), label)

expect_equal <- function(current, target, tolerance = 1e-6, label = deparse(substitute(current))[1], ...) {
  ae <- all.equal(target, current, tolerance = tolerance, ...)
  .report(isTRUE(ae), label, if (!isTRUE(ae)) ae)
}

## evaluate 'expr', collecting warnings; returns list(value, warnings, error)
capture <- function(expr) {
  w <- character()
  val <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(conditionMessage(e), class = "captured_error")),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  err <- if (inherits(val, "captured_error")) unclass(val) else NULL
  list(value = if (is.null(err)) val, warnings = w, error = err)
}

expect_no_error <- function(expr, label = deparse(substitute(expr))[1]) {
  r <- capture(expr)
  .report(is.null(r$error), label, r$error)
  invisible(r$value)
}

expect_error <- function(expr, pattern = "", label = deparse(substitute(expr))[1]) {
  r <- capture(expr)
  .report(!is.null(r$error) && grepl(pattern, r$error), label,
          if (is.null(r$error)) "no error" else r$error)
}

expect_warning <- function(expr, pattern = "", label = deparse(substitute(expr))[1]) {
  r <- capture(expr)
  .report(is.null(r$error) && any(grepl(pattern, r$warnings)), label,
          c(r$error, if (!length(r$warnings)) "no warning" else r$warnings))
  invisible(r$value)
}

expect_silent <- function(expr, label = deparse(substitute(expr))[1]) {
  r <- capture(expr)
  .report(is.null(r$error) && !length(r$warnings), label, c(r$error, r$warnings))
  invisible(r$value)
}

## call at the end of every test file: makes R CMD check fail on any FAIL
finish <- function() {
  cat(sprintf("\n%d tests, %d failed\n", .ntest, .nfail))
  if (.nfail > 0L) stop(.nfail, " test(s) failed", call. = FALSE)
}
