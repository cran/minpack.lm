## Bounded fits: optimisation at active bounds and inference for pinned parameters
source("helpers/expect.R")
source("helpers/nist.R")

Tr <- Puromycin[Puromycin$state == "treated", ]
mm <- rate ~ Vm * conc/(K + conc)
free <- nlsLM(mm, data = Tr, start = list(Vm = 200, K = .1))

cat("\n== defaults: bounded fits as in 1.2-4 ==\n")
## a parameter starting on its upper bound cannot leave it with forward differences
f <- nlsLM(mm, data = Tr, start = list(Vm = 300, K = .1), upper = c(300, 1))
expect_equal(unname(coef(f)["Vm"]), 300, 0, label = "default: stuck on the upper bound (as 1.2-4)")
expect_true(identical(names(f), c("m", "convInfo", "data", "call", "control")),
            "default: components as in 1.2-4")
expect_equal(f$convInfo$finTol, sqrt(.Machine$double.eps), 0, label = "default: finTol as in 1.2-4")
f0 <- nlsLM(mm, data = Tr, start = list(Vm = 200, K = .1), lower = c(0, 0.08))
expect_true(inherits(f0, "nls") && !inherits(f0, "nlsLM") && is.null(f0$atBound),
            "default: class 'nls', no atBound")
expect_true(all(is.finite(summary(f0)$coefficients[, 2])) && df.residual(f0) == 10L,
            "default: SEs for all parameters, df = n - 2 (as 1.2-4)")

## everything below: legacy = FALSE (active-set refinement, backward differences)
nlsLM0 <- nlsLM
nlsLM <- function(...) {
  cl <- match.call(); cl[[1L]] <- quote(nlsLM0)
  cl$control <- c(if (is.null(cl$control)) list() else eval(cl$control, parent.frame()), legacy = FALSE)
  eval(cl, parent.frame())
}

cat("\n== starting on a bound with an interior optimum ==\n")
f <- nlsLM(mm, data = Tr, start = list(Vm = 300, K = .1), upper = c(300, 1))
expect_equal(coef(f), coef(free), 1e-5, label = "leaves the upper bound (backward differences)")
expect_true(inherits(f, "nls") && !inherits(f, "nlsLM"), "no active bound -> plain 'nls' object")
expect_true(all(f$atBound == ""), "atBound all empty")
f <- nlsLM(mm, data = Tr, start = list(Vm = 200, K = .01), lower = c(0, .01))
expect_equal(coef(f), coef(free), 1e-6, label = "leaves the lower bound")
f <- nlsLM(mm, data = Tr, start = list(Vm = 300, K = .1), upper = c(300, 1), jac = function(p) {
  x <- Tr$conc; -cbind(x/(p[[2]] + x), -p[[1]] * x/(p[[2]] + x)^2) })
expect_equal(coef(f), coef(free), 1e-5, label = "leaves the upper bound with user jac")

cat("\n== pinned parameter (legacy = FALSE) ==\n")
f0 <- nlsLM(mm, data = Tr, start = list(Vm = 200, K = .1), lower = c(0, 0.08))
expect_true(inherits(f0, "nls") && !inherits(f0, "nlsLM") && identical(unname(f0$atBound), c("", "lower")),
            "legacy = FALSE: class 'nls', bound reported in atBound")

cat("\n== fixAtBound = TRUE: estimates and inference = model with the parameter fixed ==\n")
f <- nlsLM(mm, data = Tr, start = list(Vm = 200, K = .1), lower = c(0, 0.08),
           control = list(fixAtBound = TRUE))
expect_equal(coef(f), coef(f0), 0, label = "fixAtBound does not change the estimates")
g <- nls(rate ~ Vm * conc/(0.08 + conc), data = Tr, start = list(Vm = 200))
expect_true(inherits(f, "nlsLM") && identical(unname(f$atBound), c("", "lower")), "K flagged at lower bound")
expect_equal(coef(f)[["Vm"]], coef(g)[["Vm"]], 1e-7, label = "free parameter optimal given the bound")
expect_equal(unname(coef(f)["K"]), 0.08, 0, label = "K exactly at bound")
expect_equal(summary(f)$coefficients["Vm", ], summary(g)$coefficients["Vm", ], 1e-6, label = "summary row Vm")
expect_true(all(is.na(summary(f)$coefficients["K", 2:4])), "no SE/t/p for K")
expect_equal(summary(f)$sigma, summary(g)$sigma, 1e-7, label = "sigma")
expect_true(df.residual(f) == df.residual(g) && all(summary(f)$df == summary(g)$df), "df without K")
expect_equal(logLik(f), logLik(g), 1e-7, label = "logLik (and its df)")
expect_equal(AIC(f), AIC(g), 1e-7, label = "AIC")
expect_equal(vcov(f)["Vm", "Vm"], vcov(g)[1, 1], 1e-6, label = "vcov free block")
expect_true(all(is.na(vcov(f)["K", ])), "vcov NA for K")
ci <- suppressMessages(confint(f))
expect_equal(unname(ci["Vm", ]), unname(suppressMessages(confint(g))), 1e-5, label = "profile confint Vm")
expect_true(all(is.na(ci["K", ])), "no interval for K")
expect_equal(as.vector(confint.default(f)["Vm", ]), as.vector(confint.default(g)), 1e-6, label = "Wald confint")
expect_equal(fitted(f), fitted(g), 1e-7, label = "fitted", check.attributes = FALSE)
expect_equal(predict(f, data.frame(conc = .3)), predict(g, data.frame(conc = .3)), 1e-7, label = "predict")
expect_no_error(profile(f))
expect_true(f$convInfo$finTol < 1e-4, "finTol refers to the free parameters")
expect_true(any(grepl("treated as fixed: K \\(lower\\)", capture.output(print(f)))), "print notes the bound")
expect_true(any(grepl("treated as fixed", capture.output(print(summary(f, correlation = TRUE))))),
            "print(summary) notes the bound")
a <- anova(f, free)
expect_true(a$Df[2] == 1 && abs(a$`Res.Sum Sq`[1] - deviance(g)) < 1e-6, "anova(bounded, free)")
expect_equal(coef(update(f)), coef(f), 1e-10, label = "update()")

cat("\n== upper bound, several pinned, all pinned ==\n")
f <- nlsLM(mm, data = Tr, start = list(Vm = 150, K = .05), upper = c(200, 1),
           control = list(fixAtBound = TRUE))
g <- nls(rate ~ 200 * conc/(K + conc), data = Tr, start = list(K = .05))
expect_true(identical(unname(f$atBound), c("upper", "")), "Vm at upper bound")
expect_equal(coef(f)[["K"]], coef(g)[["K"]], 1e-6, label = "K optimal given Vm = 200")
f <- nlsLM(mm, data = Tr, start = list(Vm = 150, K = .1), lower = c(0, .09), upper = c(200, 1),
           control = list(fixAtBound = TRUE))
expect_true(all(f$atBound != ""), "both parameters pinned")
expect_true(is.null(f$freeFit) && df.residual(f) == 12L, "all pinned: df = n")
expect_true(all(is.na(vcov(f))) && all(is.na(summary(f)$coefficients[, 2])), "all pinned: no SEs")
expect_true(attr(logLik(f), "df") == 1L, "all pinned: logLik df = 1 (sigma)")

cat("\n== vector-valued parameter at a bound ==\n")
expect_warning(nlsLM(rate ~ Vm[state] * conc/(K + conc), data = Puromycin,
                     start = list(Vm = c(200, 160), K = .05), upper = c(Vm = 180, K = 1),
                     control = list(fixAtBound = TRUE)),
               "not adjusted")

cat("\n== NIST problems with a bound cutting off the certified solution ==\n")
## For every parameter of every problem, a lower bound 10% above the certified value
## must become active, and nlsLM must reach at least the RSS of nls(port).
ctl <- nls.lm.control(ftol = 1e-10, ptol = 1e-10, maxiter = 1000, maxfev = 1e5)
P <- lapply(nist_files, read_strd)
nWorse <- 0L; nCases <- 0L
for (p in P) for (j in seq_along(p$certified)) {
  cv <- p$certified; np <- length(cv)
  lo <- rep(-Inf, np); up <- rep(Inf, np)
  lo[j] <- cv[j] + 0.1 * abs(cv[j])         # excludes the certified value
  st <- cv; st[j] <- lo[j]
  a <- capture(nlsLM(p$formula, data = p$data, start = as.list(st), lower = lo, upper = up, control = ctl))
  b <- capture(nls(p$formula, data = p$data, start = as.list(st), lower = lo, upper = up,
                   algorithm = "port", control = nls.control(maxiter = 1000, warnOnly = TRUE)))
  nCases <- nCases + 1L
  ok <- is.null(a$error) && (is.null(b$value) || deviance(a$value) <= deviance(b$value) * (1 + 1e-6))
  if (!ok) { nWorse <- nWorse + 1L
    .report(FALSE, sprintf("%s b%d", p$name, j), c(a$error, if (!is.null(a$value))
      sprintf("RSS nlsLM %g, port %g", deviance(a$value), deviance(b$value)))) }
  else if (is.null(a$error)) expect_true(a$value$atBound[j] != "",
                                         sprintf("%s b%d: bound active and flagged", p$name, j))
}
expect_true(nCases > 100 && nWorse == 0L, sprintf("%d bounded NIST fits, none worse than port", nCases))

finish()
