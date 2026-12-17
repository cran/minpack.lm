## Reader for the NIST StRD nonlinear regression files in inst/NIST/
## (installed: system.file("NIST", package = "minpack.lm")).
## The .dat files are the original NIST/ITL Statistical Reference Datasets
## (https://www.itl.nist.gov/div898/strd/nls/nls_main.shtml), a U.S.
## Government work; copies taken from inst/original of CRAN package 'NISTnls'.
## Everything (model, both starting vectors, certified parameters, certified
## standard deviations, certified RSS, data) is parsed from the files, so no
## certified value is transcribed by hand.

read_strd <- function(file) {
  num <- function(s) as.numeric(sub("E", "e", s, fixed = TRUE))
  L <- readLines(file, warn = FALSE)
  difficulty <- sub("^\\s*(\\w+) Level of Difficulty.*", "\\1",
                    grep("Level of Difficulty", L, value = TRUE))
  ## model text, between "n Parameters (b1 to bn)" and the parameter table
  i0 <- grep("Parameters \\(", L)[1]
  i1 <- grep("Starting", L); i1 <- i1[i1 > i0][1]
  ml <- trimws(L[(i0 + 1L):(i1 - 1L)])
  ml <- ml[nzchar(ml) & !grepl("^pi\\s*=", ml)]          # Roszman1 defines pi
  m <- paste(ml, collapse = " ")
  m <- gsub("\\+\\s*e\\s*$", "", m)                       # drop "+ e"
  m <- gsub("\\*\\*", "^", m)
  m <- gsub("[", "(", m, fixed = TRUE)
  m <- gsub("]", ")", m, fixed = TRUE)
  m <- gsub("arctan", "atan", m, fixed = TRUE)
  m <- sub("=", "~", m, fixed = TRUE)
  ## parameter table: name, start 1, start 2, certified value, certified SD
  pl <- grep("^\\s*b\\d+\\s*=", L, value = TRUE)
  tok <- strsplit(trimws(sub("^\\s*(b\\d+)\\s*=", "\\1 ", pl)), "\\s+")
  pn <- vapply(tok, `[`, "", 1L)
  v <- t(vapply(tok, function(t) num(t[2:5]), numeric(4)))
  ## data block: the last "Data:" line carries the column names
  di <- tail(grep("^Data:", L), 1L)
  cn <- strsplit(trimws(sub("^Data:", "", L[di])), "\\s+")[[1L]]
  dl <- trimws(L[(di + 1L):length(L)]); dl <- dl[nzchar(dl)]
  dat <- as.data.frame(do.call(rbind, lapply(strsplit(dl, "\\s+"), num)))
  names(dat) <- cn
  list(name = sub("\\.dat$", "", basename(file)), difficulty = difficulty,
       formula = as.formula(m, env = globalenv()), data = dat,
       start = list(setNames(v[, 1L], pn), setNames(v[, 2L], pn)),
       certified = setNames(v[, 3L], pn), certifiedSE = setNames(v[, 4L], pn),
       rss = num(sub(".*:\\s*", "", grep("Residual Sum of Squares", L, value = TRUE))),
       nobs = as.integer(sub(".*:\\s*", "", grep("Number of Observations", L, value = TRUE))))
}

## log relative error = number of correct significant digits (NIST's LRE)
LRE <- function(est, cert) {
  r <- ifelse(cert == 0, abs(est), abs(est - cert) / abs(cert))
  pmin(-log10(pmax(r, 1e-16)), 15)
}
