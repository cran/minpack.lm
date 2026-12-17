## nls.lm(): the low-level interface
source("helpers/expect.R")

## example from ?nls.lm
set.seed(1)
x <- seq(0, 5, length = 100)
getPred <- function(parS, xx) parS$a * exp(xx * parS$b) + parS$c
pp <- list(a = 9, b = -1, c = 6)
y <- getPred(pp, x) + rnorm(length(x), sd = .1)
res <- function(p, observed, xx) observed - getPred(p, xx)

cat("\n== basic fit, list and vector parameters ==\n")
o <- expect_silent(nls.lm(par = list(a = 3, b = -.001, c = 1), fn = res, observed = y, xx = x))
expect_true(o$info %in% 1:4, "converged")
expect_equal(unlist(o$par), unlist(pp), 0.05, label = "close to the truth")
resv <- function(p, observed, xx) observed - (p[["a"]] * exp(xx * p[["b"]]) + p[["c"]])
ov <- nls.lm(par = c(a = 3, b = -.001, c = 1), fn = resv, observed = y, xx = x)
expect_equal(unlist(ov$par), unlist(o$par), 1e-6, label = "numeric par = list par")

cat("\n== agrees with nlsLM and nls ==\n")
f <- nlsLM(y ~ a * exp(b * x) + c, start = c(a = 3, b = -.001, c = 1))
g <- nls(y ~ a * exp(b * x) + c, start = c(a = 9, b = -1, c = 6))
expect_equal(coef(f), unlist(o$par), 1e-6, label = "nlsLM = nls.lm")
expect_equal(coef(g), unlist(o$par), 1e-5, label = "nls = nls.lm")
expect_equal(sqrt(diag(vcov(o))), summary(g)$coefficients[, 2], 1e-4,
             label = "vcov.nls.lm SEs = nls SEs")

cat("\n== methods ==\n")
expect_equal(deviance(o), sum(o$fvec^2), label = "deviance")
expect_true(df.residual(o) == 97L, "df.residual")
expect_equal(residuals(o), o$fvec, label = "residuals")
s <- summary(o)
expect_equal(unname(s$coefficients[, 2]), unname(sqrt(diag(vcov(o)))), 1e-8,
             label = "summary SEs = sqrt(diag(vcov))")
expect_true(length(capture.output(print(s))) > 3, "print(summary)")
expect_true(length(capture.output(print(o))) > 1, "print")
ci <- confint(o)
expect_true(all(ci[, 1] < unlist(o$par) & ci[, 2] > unlist(o$par)), "confint brackets estimates")

cat("\n== analytic jacobian ==\n")
jac <- function(p, observed, xx) {
  e <- exp(xx * p$b)
  -cbind(e, p$a * xx * e, 1)
}
oj <- expect_silent(nls.lm(par = list(a = 3, b = -.001, c = 1), fn = res, jac = jac,
                           observed = y, xx = x))
expect_equal(unlist(oj$par), unlist(o$par), 1e-6, label = "lmder = lmdif")
expect_error(nls.lm(par = list(a = 3, b = -.001, c = 1), fn = res,
                    jac = function(p, ...) c(1, 2, 3), observed = y, xx = x), "length")

cat("\n== bounds ==\n")
ob <- nls.lm(par = list(a = 3, b = -.001, c = 1), lower = c(0, -0.5, 0), fn = res,
             observed = y, xx = x)
expect_equal(ob$par$b, -0.5, label = "b stops at its lower bound")
ol <- nls.lm(par = list(a = 3, b = -.001, c = 1), lower = list(0, -0.5, 0), fn = res,
             observed = y, xx = x)
expect_equal(unlist(ol$par), unlist(ob$par), 1e-12, label = "list bounds = vector bounds")
expect_error(nls.lm(par = list(a = 3, b = -.001, c = 1), lower = c(0, 0), fn = res,
                    observed = y, xx = x), "length\\(lower\\)")
## lower > upper: held at 'upper' with a warning (as <= 1.2-4, which clamped silently)
oh <- expect_warning(nls.lm(par = list(a = 3, b = 0, c = 1), lower = c(0, 1, 0), upper = c(Inf, 0, Inf),
                            fn = res, observed = y, xx = x), "larger")
expect_equal(oh$par$b, 0, label = "lower > upper: parameter held at 'upper'")
## NA bounds: no bound (as <= 1.2-4)
on <- nls.lm(par = list(a = 3, b = -.001, c = 1), lower = c(NA, -0.5, NA), upper = c(NA, NA, NA),
             fn = res, observed = y, xx = x)
expect_equal(unlist(on$par), unlist(ob$par), 1e-12, label = "NA bounds = no bounds")
## starting values outside the bounds: moved onto the bounds silently (as <= 1.2-4)
expect_silent(nls.lm(par = list(a = 3, b = -.001, c = 1), lower = c(5, -1, 0), fn = res,
                         observed = y, xx = x))
expect_error(nls.lm(par = list(a = c(1, 2), b = 1), fn = function(p) 1:3), "length 1")

cat("\n== control ==\n")
expect_warning(nls.lm(par = list(a = 3, b = -.001, c = 1), fn = res, observed = y, xx = x,
                      control = nls.lm.control(maxiter = 2)), "maxiter")
expect_warning(nls.lm(par = list(a = 3, b = -.001, c = 1), fn = res, observed = y, xx = x,
                      control = nls.lm.control(maxiter = 2000)), "1024")
tr <- capture.output(invisible(nls.lm(par = list(a = 3, b = -.001, c = 1), fn = res, observed = y,
                            xx = x, control = nls.lm.control(nprint = 1))))
expect_true(length(tr) > 2 && all(grepl("^It\\.", tr)), "nprint = 1 traces iterations")
expect_true(length(o$rsstrace) == o$niter + 1L && all(diff(o$rsstrace) <= 1e-12),
            "rsstrace is non-increasing")


cat("\n== extra arguments for fn passed by position after 'control' (spant) ==\n")
fpos <- function(p, obs, xx, w) w * (obs - p[1] * exp(-p[2] * xx))
xx0 <- 1:10; yy0 <- 3 * exp(-0.3 * xx0)
op <- nls.lm(c(1, 0.1), NULL, NULL, fpos, NULL, nls.lm.control(), yy0, xx0, 1)
expect_equal(unname(op$par), c(3, 0.3), 1e-6, label = "positional fn arguments reach fn")

finish()
