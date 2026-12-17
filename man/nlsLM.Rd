\name{nlsLM}
\alias{nlsLM}
\alias{print.nlsLM}
\alias{summary.nlsLM}
\alias{print.summary.nlsLM}
\alias{vcov.nlsLM}
\alias{confint.nlsLM}
\alias{profile.nlsLM}
\alias{df.residual.nlsLM}
\alias{logLik.nlsLM}
\alias{hatvalues.nlsLM}
\encoding{UTF-8}
\title{Standard 'nls' framework that uses 'nls.lm' for fitting}
\description{
  \code{nlsLM} is a modified version of \code{\link{nls}} that uses \code{nls.lm} for fitting. 
  Since an object of class 'nls' is returned, all generic functions such as \code{\link{anova}}, 
  \code{\link{coef}}, \code{\link{confint}}, \code{\link{deviance}}, \code{\link{df.residual}}, 
  \code{\link{fitted}}, \code{\link{formula}}, \code{\link{logLik}}, \code{\link{predict}},
  \code{\link{print}}, \code{\link{profile}}, \code{\link{residuals}}, \code{\link{summary}},
  \code{\link{update}}, \code{\link{vcov}} and \code{\link{weights}} are applicable.  
}

\usage{
nlsLM(formula, data = parent.frame(), start, jac = NULL, 
      algorithm = "LM", control = nls.lm.control(), 
      lower = NULL, upper = NULL, trace = FALSE, subset, 
      weights, na.action, model = FALSE, \dots)
}

\arguments{
   \item{formula}{a nonlinear model \code{\link{formula}} including variables and parameters. Will be coerced to a formula if necessary.}
  \item{data}{an optional data frame in which to evaluate the variables in \code{formula} and \code{weights}.  
  Can also be a list or an environment, but not a matrix.}
  \item{start}{a named list or named numeric vector of starting estimates.}
  \item{jac}{\code{NULL} (default; finite-difference Jacobian), a function returning the Jacobian of the
  residual function (see \code{\link{nls.lm}}; it receives the parameters as the only argument), or \code{"auto"}
  to use the \code{"gradient"} attribute of the model's right-hand side (selfStart models such as
  \code{\link{SSlogis}} or functions created with \code{\link{deriv}}), which avoids the finite-difference
  evaluations. The analytic Jacobian (\code{"auto"}) is only used for models with scalar parameters.}
  \item{algorithm}{only method \code{"LM"} (Levenberg-Marquardt) is implemented.}
  \item{control}{an optional list of control settings.  See \code{\link{nls.lm.control}} for 
  the names of the settable control values and their effect. Two further elements are read by
  \code{nlsLM} only (they are not arguments of \code{nls.lm.control}; give them as e.g.
  \code{control = list(legacy = FALSE)} or \code{control = c(nls.lm.control(maxiter = 200), legacy = FALSE)}):
  \describe{
    \item{\code{legacy}}{logical, default \code{TRUE}: fits and the returned object are those of
      version 1.2-4, on which other packages rely. \code{FALSE} (recommended for bounded fits)
      refines bounded fits, uses backward finite differences at upper bounds, and returns the
      components \code{atBound} and \code{dataClasses} and the achieved
      \code{convInfo$finTol}; see \sQuote{Details}. Fits without bounds give the same estimates
      either way.}
    \item{\code{fixAtBound}}{logical, default \code{FALSE}. \code{TRUE} (implies
      \code{legacy = FALSE}) treats parameters that end on a bound as fixed for inference
      (see \sQuote{Details}).}
  }}
  \item{lower}{A numeric vector of lower bounds on each parameter. If not given, the default lower bound for each parameter is set to \code{-Inf}.
  Named vectors (or lists) whose names are all parameter names are matched to \code{start} by name, so only the constrained parameters need to be given; other names are ignored and the bounds are used by position, as in earlier versions. Unnamed vectors of length one are recycled.}
  \item{upper}{A numeric vector of upper bounds on each parameter. If not given, the default upper bound for each parameter is set to \code{Inf}. Matched as \code{lower}.
  \code{NA} in \code{lower} or \code{upper} means no bound. If a lower bound is larger than the upper bound,
  the parameter is held at the upper bound, with a warning (earlier versions did so silently).}
  \item{trace}{logical value indicating if a trace of the iteration progress should be printed. Default is \code{FALSE}. If \code{TRUE}, the residual (weighted) sum-of-squares and the parameter values are printed at the conclusion of each iteration.}
  \item{subset}{an optional vector specifying a subset of observations to be used in the fitting process.}
  \item{weights}{an optional numeric vector of (fixed) weights.  When
   present, the objective function is weighted least squares.  See the
   \code{wfct} function for options for easy specification of weighting
   schemes. }
  \item{na.action}{a function which indicates what should happen when the data contain \code{NA}s. The default is set by the \code{na.action} setting of \code{\link{options}}, and is \code{\link{na.fail}} if that is unset. The \sQuote{factory-fresh} default is \code{\link{na.omit}}. Value \code{\link{na.exclude}} can be useful.}
  \item{model}{logical. If true, the model frame is returned as part of the object. Default is \code{FALSE}.}
  \item{\dots}{Additional optional arguments. None are used at present; they are ignored with a warning.}
}

\details{
The standard \code{\link{nls}} function was modified in several ways to incorporate the Levenberg-Marquardt type \code{\link{nls.lm}} fitting algorithm. The \code{formula} is transformed into a function that returns a vector of (weighted) residuals whose sum square is minimized by \code{\link{nls.lm}}. The optimized parameters are then transferred
to \code{nlsModel} in order to obtain an object of class 'nlsModel'. The internal C function \code{C_nls_iter} and \code{nls_port_fit} were removed to avoid subsequent "Gauss-Newton", "port" or "plinear" types of optimization of \code{nlsModel}. Several other small modifications were made in order to make all generic functions work on the output.

\emph{Bounds.} \code{nls.lm} enforces \code{lower}/\code{upper} by moving parameters onto the
bounds. On its own this can stop the iteration before the remaining parameters are optimal, and a
parameter started on its upper bound cannot leave it (the forward finite-difference step is clamped
back onto the bound). This is the behaviour of the default \code{legacy = TRUE}, kept because other
packages rely on its results. With the \code{control} element \code{legacy = FALSE}, \code{nlsLM} refines bounded fits with
an active-set step: parameters on a bound are held there, the others are re-optimised, newly bounded
parameters are added, and a parameter is released again if moving it into the feasible region lowers
the residual sum of squares; finite-difference derivatives use backward differences at an upper
bound (also in the final \code{nlsModel}). On 118 NIST StRD problems with an active bound, the
default reached a higher residual sum of squares than \code{nls(algorithm = "port")} in 114 cases,
\code{legacy = FALSE} in none (see \code{vignette("validation", package = "minpack.lm")}).
Fits without bounds are the same with both settings.

With \code{legacy = FALSE}, parameters that end on a bound are listed in \code{atBound}. By default the inference
is that of earlier versions (all parameters treated as free, class \code{"nls"}). With
\code{fixAtBound = TRUE} in \code{control}, the object gets class \code{c("nlsLM", "nls")}, and inference
treats the parameters on bounds as \emph{fixed}: \code{summary} shows
\code{NA} standard errors for them, they do not count as estimated parameters in the residual
degrees of freedom, \code{sigma}, \code{logLik}/\code{AIC}, and \code{vcov}, \code{confint}
and \code{profile} refer to the free parameters only (this equals fitting the model with these
parameters replaced by constants). Fits without an active bound are ordinary \code{"nls"} objects.
These standard errors are conditional on the active set; they do not account for the
uncertainty of whether a parameter really belongs on its bound.

Since the 'nlsModel' object is built at the parameter values returned by \code{\link{nls.lm}}, a singular gradient
matrix at that point (e.g. a parameter at a bound that makes another one unidentifiable) gives the error
\dQuote{singular gradient matrix at initial parameter estimates}, as in earlier versions (the message is kept
because other packages test for it; it refers to the solution, not the starting values).
If \code{nls.lm} terminates without convergence (\code{convInfo$stopCode} not in 1--4), \code{convInfo$isConv}
is \code{FALSE}; \code{nls.lm} warns if \code{maxiter} is reached. With \code{legacy = FALSE},
\code{convInfo$finTol} is the achieved relative-offset convergence criterion at the solution, as in
\code{\link{nls}}; with \code{legacy = TRUE} it is the default \code{ftol}, as in earlier versions.

The \code{control} list stored in the returned call combines \code{control} with \code{\link{nls.control}()}
defaults, so that \code{update} re-uses the user's settings and \code{profile} (which refines with Gauss-Newton
iterations) finds the settings it needs. A positive \code{scaleOffset} (as in \code{\link{nls.control}}),
e.g. \code{control = c(nls.lm.control(), scaleOffset = 1)}, keeps the convergence criterion finite for
zero-residual fits.
}

\value{
  A list of
  \item{m}{an \code{nlsModel} object incorporating the model.}
  \item{data}{the expression that was passed to \code{nls} as the data argument.  The actual data values are present in the environment of the \code{m} component.}
  \item{call}{the matched call.}
  \item{convInfo}{a list with convergence information.}
  \item{control}{the control \code{list} used, see the \code{control} argument.}
  \item{na.action}{the \code{"na.action"} attribute (if any) of the model frame.}
  \item{dataClasses}{with \code{legacy = FALSE}: the \code{"dataClasses"} attribute (if any) of the \code{"terms"} attribute of the model frame (used by \code{predict} to check the new data).}
  \item{model}{if \code{model = TRUE}, the model frame.}
  \item{weights}{if \code{weights} is supplied, the weights.}
  \item{atBound}{with \code{legacy = FALSE}, if \code{lower} or \code{upper} is supplied: a named character vector with
    \code{"lower"}, \code{"upper"} or \code{""} for each parameter.}
  \item{freeFit}{if \code{fixAtBound = TRUE} and parameters are at bounds: an \code{"nls"} object for the model with these
    parameters fixed, used by the methods for class \code{"nlsLM"} (\code{NULL} if all
    parameters are at bounds).}
  The object has class \code{"nls"}, or \code{c("nlsLM", "nls")} if \code{control}
  element \code{fixAtBound = TRUE} and parameters are at bounds.
}

\references{
Bates, D. M. and Watts, D. G. (1988)
\emph{Nonlinear Regression Analysis and Its Applications}, Wiley

Bates, D. M. and Chambers, J. M. (1992)
\emph{Nonlinear models.}
Chapter 10 of \emph{Statistical Models in S} eds J. M. Chambers and T. J. Hastie, Wadsworth & Brooks/Cole.

J.J. More, "The Levenberg-Marquardt algorithm: implementation and theory," 
in \emph{Lecture Notes in Mathematics}
\bold{630}: Numerical Analysis, G.A. Watson (Ed.), Springer-Verlag: Berlin, 1978, pp. 105-116.
}

\author{Andrej-Nikolai Spiess and Katharine M. Mullen}

\seealso{\code{\link{nls.lm}}, \code{\link{nls}}, \code{\link{nls.lm.control}}, \code{\link{optim}}}

\examples{
### Examples from 'nls' doc ###
DNase1 <- subset(DNase, Run == 1)
## using a selfStart model
fm1DNase1 <- nlsLM(density ~ SSlogis(log(conc), Asym, xmid, scal), DNase1)
## using logistic formula
fm2DNase1 <- nlsLM(density ~ Asym/(1 + exp((xmid - log(conc))/scal)),
                 data = DNase1, 
                 start = list(Asym = 3, xmid = 0, scal = 1))

## all generics are applicable
coef(fm1DNase1)
confint(fm1DNase1)
deviance(fm1DNase1)
df.residual(fm1DNase1)
fitted(fm1DNase1)
formula(fm1DNase1)
logLik(fm1DNase1)
predict(fm1DNase1)
print(fm1DNase1)
profile(fm1DNase1)
residuals(fm1DNase1)
summary(fm1DNase1)
update(fm1DNase1)
vcov(fm1DNase1)
weights(fm1DNase1)

## weighted nonlinear regression using 
## inverse squared variance of the response
## gives same results as original 'nls' function
Treated <- Puromycin[Puromycin$state == "treated", ]
var.Treated <- tapply(Treated$rate, Treated$conc, var)
var.Treated <- rep(var.Treated, each = 2)
Pur.wt1 <- nls(rate ~ (Vm * conc)/(K + conc), data = Treated, 
               start = list(Vm = 200, K = 0.1), weights = 1/var.Treated^2)
Pur.wt2 <- nlsLM(rate ~ (Vm * conc)/(K + conc), data = Treated, 
               start = list(Vm = 200, K = 0.1), weights = 1/var.Treated^2)
all.equal(coef(Pur.wt1), coef(Pur.wt2))

## 'nlsLM' can fit zero-noise data
## in contrast to 'nls' (unless nls.control(scaleOffset = 1) is used)
x <- 1:10
y <- 2*x + 3                           
## 'nls' fails here ("number of iterations exceeded maximum of 50"):
try(nls(y ~ a + b * x, start = list(a = 0.12345, b = 0.54321)))
nlsLM(y ~ a + b * x, start = list(a = 0.12345, b = 0.54321))

### Examples from 'nls.lm' doc
set.seed(123)
## values over which to simulate data 
x <- seq(0,5, length = 100)
## model based on a list of parameters 
getPred <- function(parS, xx) parS$a * exp(xx * parS$b) + parS$c 
## parameter values used to simulate data
pp <- list(a = 9, b = -1, c = 6)
## simulated data with noise  
simDNoisy <- getPred(pp, x) + rnorm(length(x), sd = .1)
## make model
mod <- nlsLM(simDNoisy ~ a * exp(b * x) + c, 
             start = c(a = 3, b = -0.001, c = 1), 
             trace = TRUE)     
## plot data
plot(x, simDNoisy, main = "data")
## plot fitted values
lines(x, fitted(mod), col = 2, lwd = 2)

## create declining cosine
## with noise
TT <- seq(0, 8, length = 501)
Ndet <- 1000 * exp(-TT/2.2) * (1 + 0.25 * cos(8 * TT))
N <- Ndet + rnorm(length(Ndet), sd = .01 * max(Ndet))
## make model
mod <- nlsLM(N ~ N0 * exp(-TT/tau) * (1 + a * cos(f0 * TT)), 
             start = c(tau = 2.2, N0 = 1500, a = 0.25, f0 = 10), 
             trace = TRUE)  

## plot data
plot(TT, N, main = "data")
## plot fitted values
lines(TT, fitted(mod), col = 2, lwd = 2)

## analytic Jacobian from a selfStart model
fm3DNase1 <- nlsLM(density ~ SSlogis(log(conc), Asym, xmid, scal), DNase1,
                   jac = "auto")
all.equal(coef(fm1DNase1), coef(fm3DNase1), tolerance = 1e-6)

## bounds given by name, only for the constrained parameter;
## K ends on its bound; with fixAtBound = TRUE it is treated as fixed in the summary
fmB <- nlsLM(rate ~ (Vm * conc)/(K + conc), data = Treated,
             start = list(Vm = 200, K = 0.1), lower = c(K = 0.08),
             control = list(fixAtBound = TRUE))
fmB$atBound
summary(fmB)

## vector-valued parameters, as in 'nls'
nlsLM(rate ~ Vm[state] * conc/(K + conc), data = Puromycin,
      start = list(Vm = c(200, 160), K = 0.05))
}
\keyword{nonlinear}
\keyword{optimize}
\keyword{regression}
