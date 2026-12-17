## wfct(): weighting helper
source("helpers/expect.R")

Tr <- Puromycin[Puromycin$state == "treated", ]
mm <- rate ~ Vm * conc/(K + conc)
st <- c(Vm = 200, K = 0.05)

cat("\n== equals explicit weights ==\n")
f1 <- nlsLM(mm, data = Tr, start = st, weights = wfct(1/rate))
f2 <- nlsLM(mm, data = Tr, start = st, weights = 1/Tr$rate)
expect_equal(coef(f1), coef(f2), 1e-10, label = "wfct(1/rate)")
f1 <- nlsLM(mm, data = Tr, start = st, weights = wfct(sqrt(conc)))
f2 <- nlsLM(mm, data = Tr, start = st, weights = sqrt(Tr$conc))
expect_equal(coef(f1), coef(f2), 1e-10, label = "wfct(sqrt(conc))")
w <- 1/rep(tapply(Tr$rate, Tr$conc, var), each = 2)
f1 <- nlsLM(mm, data = Tr, start = st, weights = wfct(1/error^2))
f2 <- nlsLM(mm, data = Tr, start = st, weights = w)
expect_equal(coef(f1), coef(f2), 1e-7, label = "wfct(1/error^2)")
u <- nlsLM(mm, data = Tr, start = st)
f1 <- nlsLM(mm, data = Tr, start = st, weights = wfct(1/fitted^2))
f2 <- nlsLM(mm, data = Tr, start = st, weights = 1/fitted(u)^2)
expect_equal(coef(f1), coef(f2), 1e-10, label = "wfct(1/fitted^2)")
f1 <- nls(mm, data = Tr, start = st, weights = wfct(1/rate))
expect_equal(coef(f1), coef(nls(mm, data = Tr, start = st, weights = 1/Tr$rate)), 1e-10,
             label = "works with nls() too")

cat("\n== calling contexts (1.2-4 used the outermost call) ==\n")
g <- function(d) nlsLM(mm, data = d, start = st, weights = wfct(1/fitted^2))
expect_equal(coef(g(Tr)), coef(f2), 1e-10, label = "inside a function")
expect_equal(coef(local(nlsLM(mm, data = Tr, start = st, weights = wfct(1/fitted^2)))),
             coef(f2), 1e-10, label = "inside local()")
expect_equal(coef(tryCatch(minpack.lm::nlsLM(mm, data = Tr, start = st,
                                             weights = wfct(1/fitted^2)))),
             coef(f2), 1e-10, label = "inside tryCatch(), pkg::nlsLM")
expect_error(wfct(1/rate), "only be used inside")

cat("\n== 'error' weights with unsorted predictor ==\n")
set.seed(5); o <- sample(nrow(Tr)); TrS <- Tr[o, ]
f1 <- nlsLM(mm, data = TrS, start = st, weights = wfct(1/error^2))
f2 <- nlsLM(mm, data = TrS, start = st, weights = w[o])
expect_equal(coef(f1), coef(f2), 1e-7, label = "unsorted conc")
expect_error(nlsLM(mm, data = Tr[!duplicated(Tr$conc), ], start = st,
                   weights = wfct(1/error^2)), "replicates")

finish()
