## Regression tests for bugs fixed in minpack.lm 1.3-1 (one block per NEWS item)
source("helpers/expect.R")

Tr <- Puromycin[Puromycin$state == "treated", ]
mm <- rate ~ Vm * conc/(K + conc)
st <- list(Vm = 200, K = 0.1)
ref <- nls(mm, data = Tr, start = st)

cat("\n== singular gradient at the solution: error, as in <= 1.2-4 ==\n")
## packages detect failed fits by this error (and match its text)
set.seed(3); x1 <- 1:20; y1 <- 5 + 0.1 * x1 + rnorm(20, sd = .05)
expect_error(nlsLM(y1 ~ a * exp(-b * x1) + c, start = list(a = 1, b = .5, c = 1),
                   lower = c(-Inf, 0, -Inf)),
             "singular gradient matrix at initial parameter estimates")
## growthcurver: a rate at its bound 0 leaves the capacity unidentified
gt <- 1:20
gn <- c(3.00232, 2.993543, 3.001265, 3.009611, 3.00309, 3.01024, 2.993298, 3.007662, 2.99934,
        2.993723, 3.006262, 2.993025, 2.97997, 3.005952, 2.993092, 2.981055, 3.000662,
        3.000605, 3.00485, 3.01114) * 1e-3
gn <- gn - min(gn)
expect_error(nlsLM(n ~ k/(1 + ((k - n0)/n0) * exp(-r * t)), data = data.frame(t = gt, n = gn),
                   start = list(k = max(gn), n0 = min(gn[gn > 0]), r = 0.001),
                   control = list(maxiter = 500), lower = c(median(gn), 0, 0),
                   upper = c(Inf, max(gn), Inf)),
             "singular gradient", label = "growthcurver: unsolvable data still an error")

cat("\n== NA bounds and lower > upper in nlsLM (as <= 1.2-4) ==\n")
f <- expect_silent(nlsLM(mm, data = Tr, start = st, lower = c(NA, 0), upper = c(NA, NA)))
expect_equal(coef(f), coef(nlsLM(mm, data = Tr, start = st, lower = c(-Inf, 0))), 1e-10,
             label = "NA bound = no bound")
f <- expect_warning(nlsLM(mm, data = Tr, start = st, lower = c(0, 0.2), upper = c(Inf, 0.1)), "larger")
expect_equal(unname(coef(f)["K"]), 0.1, label = "lower > upper: held at 'upper'")

cat("\n== finite differences respect 'upper' (legacy = FALSE) ==\n")
x2 <- 1:10; set.seed(2); y2 <- 2 * sqrt(1 - 0.999 * x2/10) + rnorm(10, sd = .01)
f <- expect_no_error(nlsLM(y2 ~ A * sqrt(1 - p * x2/10), start = list(A = 1, p = .5),
                           upper = c(Inf, 1), control = list(legacy = FALSE)))
g <- nls(y2 ~ A * sqrt(1 - p * x2/10), start = list(A = 1, p = .5), upper = c(Inf, 1),
         lower = c(-Inf, -Inf), algorithm = "port")
expect_equal(coef(f), coef(g), 1e-7, label = "optimum just inside the bound = nls(port)")

cat("\n== 'jac' and '...' are not passed to model.frame ==\n")
J <- function(par) {
  Vm <- par[[1]]; K <- par[[2]]; x <- Tr$conc
  -cbind(x/(K + x), -Vm * x/(K + x)^2)
}
f <- expect_no_error(nlsLM(mm, data = Tr, start = st, jac = J))
expect_equal(coef(f), coef(ref), 1e-5, label = "user jac with data frame = nls")
expect_warning(nlsLM(mm, data = Tr, start = st, foo = 1), "ignored")

cat("\n== non-convergence: convInfo is right (no warning for maxfev, as <= 1.2-4) ==\n")
f <- expect_silent(nlsLM(mm, data = Tr, start = list(Vm = 1, K = 10),
                             control = nls.lm.control(maxfev = 5)))
expect_true(!f$convInfo$isConv && f$convInfo$stopCode == 5, "maxfev: isConv FALSE, code 5")
f <- expect_warning(nlsLM(mm, data = Tr, start = list(Vm = 1, K = 10),
                          control = nls.lm.control(maxiter = 3)), "maxiter")
expect_true(!f$convInfo$isConv, "maxiter: isConv FALSE")
f <- nlsLM(mm, data = Tr, start = st)
expect_true(identical(f$convInfo$finTol, nls.lm.control()$ftol), "legacy: finTol = default ftol (as 1.2-4)")
f <- nlsLM(mm, data = Tr, start = st, control = list(legacy = FALSE))
expect_true(f$convInfo$finTol < 1e-3 && f$convInfo$finTol != nls.lm.control()$ftol,
            "legacy = FALSE: finTol is the achieved criterion, not ftol")

cat("\n== zero-residual data ==\n")
x3 <- 1:10; y3 <- 2 * x3 + 3
expect_true(inherits(try(nls(y3 ~ a + b * x3, start = list(a = 0.12345, b = 0.54321)),
                         silent = TRUE), "try-error"), "nls() fails on exact data")
f <- expect_silent(nlsLM(y3 ~ a + b * x3, start = list(a = 0.12345, b = 0.54321),
                          control = list(legacy = FALSE)))
expect_equal(coef(f), c(a = 3, b = 2), 1e-10, label = "exact coefficients")
expect_true(identical(f$convInfo$finTol, 0), "finTol is 0, not NaN")

cat("\n== update() keeps control and trace; profile() still works ==\n")
f <- nlsLM(mm, data = Tr, start = st, control = nls.lm.control(maxiter = 70, ftol = 1e-12))
expect_true(f$call$control$maxiter == 70 && f$call$control$ftol == 1e-12, "control in call")
expect_true(all(c("tol", "minFactor", "printEval", "warnOnly") %in% names(f$call$control)),
            "nls.control() elements in call")
expect_equal(coef(update(f)), coef(f), 1e-10, label = "update() reproduces fit")
expect_no_error(profile(f))
trc <- capture.output(nlsLM(mm, data = Tr, start = st, trace = TRUE))
expect_true(length(trc) > 1L, "trace = TRUE prints")
invisible(capture.output(ft <- nlsLM(mm, data = Tr, start = st, trace = TRUE)))
expect_true(isTRUE(ft$call$trace), "trace kept in call")

cat("\n== na.action / dataClasses / model ==\n")
T2 <- Tr; T2$rate[3] <- NA
f1 <- nls(mm, data = T2, start = st, na.action = na.exclude)
f2 <- nlsLM(mm, data = T2, start = st, na.action = na.exclude,
            control = list(legacy = FALSE))
expect_true(length(resid(f2)) == 12L && is.na(resid(f2)[3]), "na.exclude pads residuals")
expect_equal(fitted(f2), fitted(f1), 1e-5, label = "fitted() with na.exclude = nls")
expect_true(identical(f2$dataClasses, f1$dataClasses), "legacy = FALSE: dataClasses as nls")
expect_true(is.null(nlsLM(mm, data = Tr, start = st)$dataClasses), "legacy: no dataClasses (as 1.2-4)")
fm <- nlsLM(mm, data = Tr, start = st, model = TRUE)
expect_true(is.list(fm$model) && !any(c("Vm", "K") %in% names(fm$model)),
            "model = TRUE returns data, not parameters")

cat("\n== bounds ==\n")
f <- nlsLM(mm, data = Tr, start = st, lower = c(K = 0.07))
expect_equal(unname(coef(f)["K"]), 0.07, label = "named partial lower bound")
expect_true(coef(f)["Vm"] < 250, "Vm unaffected by K's bound")
fa <- nlsLM(mm, data = Tr, start = st, lower = c(K = 0.07, Vm = 0))
fb <- nlsLM(mm, data = Tr, start = st, lower = c(0, 0.07))
expect_equal(coef(fa), coef(fb), 1e-10, label = "named bounds in any order = positional")
## names that are not all parameter names: ignored, bounds used by position (as <= 1.2-4;
## FatTailsR passes c(gmin = , kmin = , emin = ) for parameters g, k, e)
fp <- nlsLM(mm, data = Tr, start = st, lower = c(Vmin = 0, Kmin = 0.07))
expect_equal(coef(fp), coef(fb), 1e-10, label = "unmatched names: positional")
expect_error(nlsLM(mm, data = Tr, start = st, lower = c(0, 0, 0)), "length")
expect_error(nlsLM(mm, data = Tr, start = st, lower = c(1, 1), upper = c(0, 0)), "singular",
             label = "lower > upper for all: all held at upper, nothing to fit")

cat("\n== vector-valued parameters ==\n")
g1 <- nls(rate ~ Vm[state] * conc/(K + conc), data = Puromycin,
          start = list(Vm = c(200, 160), K = .05))
g2 <- expect_no_error(nlsLM(rate ~ Vm[state] * conc/(K + conc), data = Puromycin,
                            start = list(Vm = c(200, 160), K = .05)))
expect_equal(coef(g2), coef(g1), 1e-5, label = "Vm[state] coefficients (and names) = nls")
expect_no_error(nlsLM(rate ~ Vm[state] * conc/(K + conc), data = Puromycin,
                      start = list(Vm = c(200, 160), K = .05), lower = c(Vm = 0, K = 0)))

cat("\n== jac = 'auto' ==\n")
DN <- subset(DNase, Run == 1)
f0 <- nlsLM(density ~ SSlogis(log(conc), Asym, xmid, scal), DN)
f1 <- expect_silent(nlsLM(density ~ SSlogis(log(conc), Asym, xmid, scal), DN, jac = "auto"))
expect_equal(coef(f1), coef(f0), 1e-6, label = "selfStart: auto = finite differences")
expect_warning(nlsLM(mm, data = Tr, start = st, jac = "auto"), "finite differences")

cat("\n== formulas: one-sided, external functions, start as vector ==\n")
fun <- function(x, a, b) a * exp(b * x)
set.seed(4); x4 <- 1:15; y4 <- fun(x4, 3, -.2) + rnorm(15, sd = .01)
expect_no_error(nlsLM(y4 ~ fun(x4, a, b), start = c(a = 1, b = -.1)))
expect_no_error(nlsLM(~ y4 - fun(x4, a, b), start = list(a = 1, b = -.1)))
## objects in nlsLM's own frame must not shadow user variables
n <- 99; m <- "not a model"; env <- NULL
expect_no_error(nlsLM(y4 ~ fun(x4, a, b), start = c(a = 1, b = -.1)))

finish()
