## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE, comment = "")
library(minpack.lm)
source(system.file("NIST", "read_strd.R", package = "minpack.lm"))
files <- list.files(system.file("NIST", package = "minpack.lm"), "\\.dat$", full.names = TRUE)
P <- lapply(files, read_strd)
names(P) <- vapply(P, `[[`, "", "name")
ord <- order(match(sapply(P, `[[`, "difficulty"), c("Lower", "Average", "Higher")), names(P))
P <- P[ord]

## run a fit, collecting warnings instead of printing them
quiet <- function(expr) {
  w <- character()
  val <- withCallingHandlers(tryCatch(expr, error = function(e) NULL),
                             warning = function(x) { w <<- c(w, conditionMessage(x))
                                                     invokeRestart("muffleWarning") })
  list(value = val, warned = length(w) > 0)
}
ok <- function(x) ifelse(x, "&#10003;", "&#10007;")
fmt <- function(x, d = 1) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d))

## ----recommended--------------------------------------------------------------
recommended <- function(np) nls.lm.control(ftol = 1e-10, ptol = 1e-10, maxiter = 1000,
                                           maxfev = 1000 * (np + 1))

## ----nist---------------------------------------------------------------------
nist <- do.call(rbind, lapply(P, function(p) do.call(rbind, lapply(1:2, function(s) {
  r <- quiet(nlsLM(p$formula, data = p$data, start = as.list(p$start[[s]]),
                   control = recommended(length(p$certified))))
  f <- r$value; pn <- names(p$certified)
  if (is.null(f)) return(data.frame(problem = p$name, start = s, coef = NA, se = NA, rss = NA,
                                    iter = NA, conv = FALSE, warned = TRUE))
  data.frame(problem = p$name, start = s,
             coef = min(LRE(coef(f)[pn], p$certified)),
             se   = min(LRE(summary(f)$coefficients[pn, 2], p$certifiedSE)),
             rss  = LRE(deviance(f), p$rss),
             iter = f$convInfo$finIter, conv = f$convInfo$isConv, warned = r$warned)
}))))
tab <- do.call(rbind, lapply(P, function(p) {
  a <- nist[nist$problem == p$name & nist$start == 1, ]
  b <- nist[nist$problem == p$name & nist$start == 2, ]
  data.frame(Problem = p$name, Difficulty = p$difficulty, n = nrow(p$data),
             p = length(p$certified),
             `coef 1` = fmt(a$coef), `SE 1` = fmt(a$se), `RSS 1` = fmt(a$rss), `iter 1` = a$iter,
             `coef 2` = fmt(b$coef), `SE 2` = fmt(b$se), `RSS 2` = fmt(b$rss), `iter 2` = b$iter,
             check.names = FALSE)
}))
nsolved <- sum(nist$coef >= 4, na.rm = TRUE)
knitr::kable(tab, row.names = FALSE, align = "llrrrrrrrrrr",
             caption = "LRE (correct digits) of parameters, standard errors and RSS, and iterations, from start 1 and start 2")

## ----defaults-----------------------------------------------------------------
legacy <- function(np) nls.lm.control(ftol = sqrt(.Machine$double.eps), ptol = sqrt(.Machine$double.eps),
                                      maxiter = 50, maxfev = 100 * (np + 1))
old <- do.call(rbind, lapply(P, function(p) do.call(rbind, lapply(1:2, function(s) {
  r <- quiet(nlsLM(p$formula, data = p$data, start = as.list(p$start[[s]]),
                   control = legacy(length(p$certified))))
  lc <- if (is.null(r$value)) NA else min(LRE(coef(r$value)[names(p$certified)], p$certified))
  data.frame(coef = lc, warned = r$warned)
}))))
knitr::kable(data.frame(
  Settings = c("default: ftol = ptol = 1.5e-8, maxiter = 50, maxfev = 100 (p+1)",
               "recommended: ftol = ptol = 1e-10, maxiter = 1000, maxfev = 1000 (p+1)"),
  `>= 4 digits` = c(sum(old$coef >= 4, na.rm = TRUE), nsolved),
  `2-4 digits` = c(sum(old$coef >= 2 & old$coef < 4, na.rm = TRUE), sum(nist$coef >= 2 & nist$coef < 4, na.rm = TRUE)),
  `< 2 digits` = c(sum(old$coef < 2 | is.na(old$coef)), sum(nist$coef < 2 | is.na(nist$coef))),
  `inaccurate and not warned` = c(sum(old$coef < 2 & !old$warned, na.rm = TRUE), sum(nist$coef < 2 & !nist$warned, na.rm = TRUE)),
  check.names = FALSE), caption = "Accuracy of the 52 NIST fits")

## ----bounds-------------------------------------------------------------------
ctl <- nls.lm.control(ftol = 1e-10, ptol = 1e-10, maxiter = 1000, maxfev = 1e5)
bnd <- do.call(rbind, lapply(P, function(p) do.call(rbind, lapply(seq_along(p$certified), function(j) {
  cv <- p$certified; lo <- rep(-Inf, length(cv)); lo[j] <- cv[j] + 0.1 * abs(cv[j])
  st <- cv; st[j] <- lo[j]
  a <- quiet(nlsLM(p$formula, data = p$data, start = as.list(st), lower = lo,
                   control = c(ctl, legacy = FALSE)))$value
  a0 <- quiet(nlsLM(p$formula, data = p$data, start = as.list(st), lower = lo, control = ctl))$value
  b <- quiet(nls(p$formula, data = p$data, start = as.list(st), lower = lo, algorithm = "port",
                 control = nls.control(maxiter = 1000, warnOnly = TRUE)))$value
  data.frame(problem = p$name, j = j,
             rel = if (is.null(a) || is.null(b)) NA else (deviance(a) - deviance(b)) / deviance(b),
             rel0 = if (is.null(a0) || is.null(b)) NA else (deviance(a0) - deviance(b)) / deviance(b),
             flagged = !is.null(a) && a$atBound[j] == "lower")
}))))
byp <- do.call(rbind, lapply(split(bnd, factor(bnd$problem, levels = names(P))), function(d)
  data.frame(Problem = d$problem[1], `bounded fits` = nrow(d),
             `RSS vs port (max. rel. difference)` = formatC(max(d$rel, na.rm = TRUE), format = "e", digits = 1),
             `no worse than port` = paste0(sum(d$rel <= 1e-6, na.rm = TRUE), "/", nrow(d)),
             `legacy: no worse` = paste0(sum(d$rel0 <= 1e-6, na.rm = TRUE), "/", nrow(d)),
             `bound flagged` = paste0(sum(d$flagged), "/", nrow(d)), check.names = FALSE)))
knitr::kable(byp, row.names = FALSE, align = "lrrrrr",
             caption = "nlsLM(control = list(legacy = FALSE)) with an active lower bound compared with nls(algorithm = \"port\")")

## ----pinned, echo = TRUE------------------------------------------------------
Treated <- Puromycin[Puromycin$state == "treated", ]
fit <- nlsLM(rate ~ Vm * conc/(K + conc), data = Treated,
             start = list(Vm = 200, K = 0.1), lower = c(K = 0.08),
             control = list(fixAtBound = TRUE))
summary(fit)

## the same model with K = 0.08 as a constant
summary(nls(rate ~ Vm * conc/(0.08 + conc), data = Treated, start = list(Vm = 200)))$coefficients

## ----generics-----------------------------------------------------------------
Tr <- Puromycin[Puromycin$state == "treated", ]
v <- rep(tapply(Tr$rate, Tr$conc, var), each = 2)
T2 <- Tr; T2$rate[3] <- NA
DN <- subset(DNase, Run == 1)
cases <- list(
  plain = list(formula = rate ~ Vm * conc/(K + conc), data = Tr, start = list(Vm = 200, K = .1)),
  weighted = list(formula = rate ~ Vm * conc/(K + conc), data = Tr, start = list(Vm = 200, K = .1), weights = 1/v^2),
  `na.exclude` = list(formula = rate ~ Vm * conc/(K + conc), data = T2, start = list(Vm = 200, K = .1), na.action = na.exclude),
  selfStart = list(formula = density ~ SSlogis(log(conc), Asym, xmid, scal), data = DN),
  `vector parameter` = list(formula = rate ~ Vm[state] * conc/(K + conc), data = Puromycin, start = list(Vm = c(200, 160), K = .05)))
newd <- list(data.frame(conc = .3), data.frame(conc = .3), data.frame(conc = .3), data.frame(conc = 3),
             data.frame(conc = .3, state = factor("treated", levels = levels(Puromycin$state))))
gens <- list(coef = coef, vcov = vcov, deviance = deviance, df.residual = df.residual, fitted = fitted,
             residuals = residuals, logLik = logLik, AIC = AIC, BIC = BIC, nobs = nobs, weights = weights,
             predict = function(f) predict(f), `predict(newdata)` = NULL,
             `summary (coefficients)` = function(f) summary(f)$coefficients,
             `summary (sigma)` = function(f) summary(f)$sigma,
             `summary (correlation)` = function(f) summary(f, correlation = TRUE)$correlation,
             `confint (profile)` = function(f) confint(f), confint.default = confint.default,
             profile = function(f) lapply(profile(f), function(z) range(z$tau)),
             update = function(f) coef(update(f)))
if (exists("hatvalues.nls", envir = asNamespace("stats"))) gens$hatvalues <- hatvalues
grid <- sapply(seq_along(cases), function(i) {
  cs <- cases[[i]]
  a <- do.call(nls, cs); b <- do.call(nlsLM, cs)
  sapply(names(gens), function(g) {
    fun <- if (g == "predict(newdata)") function(f) predict(f, newdata = newd[[i]]) else gens[[g]]
    err <- function(e) structure(conditionMessage(e), class = "fit_error")
    ra <- tryCatch(suppressMessages(fun(a)), error = err)
    rb <- tryCatch(suppressMessages(fun(b)), error = err)
    !inherits(rb, "fit_error") &&
      isTRUE(all.equal(unclass(ra), unclass(rb), tolerance = 1e-4, check.attributes = FALSE))
  })
})
colnames(grid) <- names(cases)
knitr::kable(data.frame(Function = rownames(grid), ok(grid), check.names = FALSE), row.names = FALSE,
             align = c("l", rep("c", ncol(grid))),
             caption = "&#10003;: nlsLM() result equals the nls() result")

## ----reproduce, echo = TRUE, eval = FALSE-------------------------------------
# source(system.file("NIST", "read_strd.R", package = "minpack.lm"))
# p <- read_strd(system.file("NIST", "MGH09.dat", package = "minpack.lm"))
# fit <- nlsLM(p$formula, data = p$data, start = as.list(p$start[[1]]))
# rbind(estimate = coef(fit), certified = p$certified)

## ----session------------------------------------------------------------------
cat(sprintf("minpack.lm %s, %s, %s\n", packageDescription("minpack.lm")$Version, R.version.string, R.version$platform))
cat("BLAS:", extSoftVersion()[["BLAS"]], "\n")

