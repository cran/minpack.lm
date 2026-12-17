## Every accessory function listed in ?nlsLM must give what it gives for nls(),
## for several kinds of fit. Tolerance is loose (1e-4) because nls (Gauss-Newton)
## and nlsLM (Levenberg-Marquardt) stop at slightly different points.
source("helpers/expect.R")

Tr <- Puromycin[Puromycin$state == "treated", ]
v <- rep(tapply(Tr$rate, Tr$conc, var), each = 2)
T2 <- Tr; T2$rate[3] <- NA
DN <- subset(DNase, Run == 1)

cases <- list(
  plain     = list(fm = rate ~ Vm * conc/(K + conc), data = Tr, start = list(Vm = 200, K = .1),
                   nd = data.frame(conc = c(.1, .5))),
  weighted  = list(fm = rate ~ Vm * conc/(K + conc), data = Tr, start = list(Vm = 200, K = .1),
                   weights = 1/v^2, nd = data.frame(conc = c(.1, .5))),
  naexclude = list(fm = rate ~ Vm * conc/(K + conc), data = T2, start = list(Vm = 200, K = .1),
                   na.action = na.exclude, nd = data.frame(conc = c(.1, .5))),
  selfStart = list(fm = density ~ SSlogis(log(conc), Asym, xmid, scal), data = DN,
                   nd = data.frame(conc = c(1, 5))),
  vectorPar = list(fm = rate ~ Vm[state] * conc/(K + conc), data = Puromycin,
                   start = list(Vm = c(200, 160), K = .05),
                   nd = data.frame(conc = c(.1, .5), state = factor(c("treated", "untreated"))))
)

generics <- list(
  coef        = function(f, cs) coef(f),
  vcov        = function(f, cs) vcov(f),
  deviance    = function(f, cs) deviance(f),
  df.residual = function(f, cs) df.residual(f),
  fitted      = function(f, cs) fitted(f),
  residuals   = function(f, cs) residuals(f),
  pearson     = function(f, cs) residuals(f, type = "pearson"),
  formula     = function(f, cs) formula(f),
  logLik      = function(f, cs) logLik(f),
  AIC         = function(f, cs) AIC(f),
  BIC         = function(f, cs) BIC(f),
  nobs        = function(f, cs) nobs(f),
  weights     = function(f, cs) weights(f),
  predict     = function(f, cs) predict(f),
  predictNew  = function(f, cs) predict(f, newdata = cs$nd),
  summary     = function(f, cs) summary(f)$coefficients,
  sigma       = function(f, cs) summary(f)$sigma,
  correlation = function(f, cs) summary(f, correlation = TRUE)$correlation,
  confint     = function(f, cs) suppressMessages(confint(f)),
  confint.def = function(f, cs) confint.default(f),
  profile     = function(f, cs) lapply(profile(f), function(z) range(z$tau)),
  update      = function(f, cs) coef(update(f)),
  print       = function(f, cs) length(capture.output(print(f))) > 0,
  printSumm   = function(f, cs) length(capture.output(print(summary(f)))) > 0,
  plotProfile = function(f, cs) { pdf(NULL); on.exit(dev.off()); plot(profile(f)); TRUE }
)
if (exists("hatvalues.nls", envir = asNamespace("stats")))      # R >= 4.5.0
  generics$hatvalues <- function(f, cs) hatvalues(f)

fit <- function(FUN, cs) {
  args <- cs[setdiff(names(cs), c("fm", "nd"))]
  do.call(FUN, c(list(formula = cs$fm), args))
}

for (cn in names(cases)) {
  cat("\n==", cn, "==\n")
  cs <- cases[[cn]]
  a <- fit(nls, cs)
  b <- expect_no_error(fit(nlsLM, cs), paste(cn, "nlsLM fit"))
  if (is.null(b)) next
  ## update() re-evaluates the stored call: make the data visible
  for (g in names(generics)) {
    ra <- capture(generics[[g]](a, cs))
    rb <- capture(generics[[g]](b, cs))
    if (!is.null(rb$error)) { .report(FALSE, paste(cn, g), rb$error); next }
    ae <- all.equal(unclass(ra$value), unclass(rb$value), tolerance = 1e-4,
                    check.attributes = FALSE)
    .report(isTRUE(ae), paste(cn, g), if (!isTRUE(ae)) ae)
  }
}

cat("\n== anova ==\n")
f1 <- nlsLM(rate ~ Vm * conc/(K + conc), data = Tr, start = list(Vm = 200, K = .1))
f0 <- nlsLM(rate ~ Vm * conc/(0.06 + conc), data = Tr, start = list(Vm = 200))
g1 <- nls(rate ~ Vm * conc/(K + conc), data = Tr, start = list(Vm = 200, K = .1))
g0 <- nls(rate ~ Vm * conc/(0.06 + conc), data = Tr, start = list(Vm = 200))
expect_equal(as.data.frame(anova(f0, f1)), as.data.frame(anova(g0, g1)), 1e-4,
             label = "anova(m0, m1)", check.attributes = FALSE)
expect_equal(coef(update(f1, data = Puromycin[Puromycin$state == "untreated", ])),
             coef(update(g1, data = Puromycin[Puromycin$state == "untreated", ])), 1e-4,
             label = "update(data = )")

finish()
