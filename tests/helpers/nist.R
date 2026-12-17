## NIST StRD files and their reader are installed with the package (inst/NIST)
source(system.file("NIST", "read_strd.R", package = "minpack.lm"))
nist_files <- list.files(system.file("NIST", package = "minpack.lm"),
                         pattern = "\\.dat$", full.names = TRUE)
