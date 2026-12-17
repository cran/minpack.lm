\name{nls.lm}
\alias{nls.lm}
\encoding{UTF-8}
\title{Addresses NLS problems with the Levenberg-Marquardt algorithm}
\description{
  The purpose of \code{nls.lm} is to minimize the sum square of the
  vector returned by the function \code{fn}, by a modification of the
  Levenberg-Marquardt algorithm. The user may also provide a 
  function \code{jac} which calculates the Jacobian.
}
\usage{
nls.lm(par, lower=NULL, upper=NULL, fn, jac = NULL,
       control = nls.lm.control(), \dots)
}
\arguments{
 \item{par}{A list or numeric vector of starting estimates. If
   \code{par} is a list, then each element must be of length 1. }
 \item{lower}{A numeric vector of lower bounds on each parameter. If
   not given, the default lower bound for each parameter is set to
   \code{-Inf}. }
 \item{upper}{A numeric vector of upper bounds on each parameter. If
   not given, the default upper bound for each parameter is set to
   \code{Inf}. \code{NA} in \code{lower} or \code{upper} means no bound.
   A parameter whose lower bound is larger than its upper bound is held at the
   upper bound, with a warning. Starting values outside the bounds are moved
   onto the bounds. }
 \item{fn}{A function that returns a vector of residuals, the sum square
   of which is to be minimized.  The first argument of \code{fn} must be
   \code{par}. }
 \item{jac}{A function to return the Jacobian for the \code{fn} function.}
 \item{control}{
    An optional list of control settings.  See \code{\link{nls.lm.control}} for
    the names of the settable control values and their effect. One further element is read
    (it is not an argument of \code{nls.lm.control}): \code{backdiff}, logical, default
    \code{FALSE}. If \code{TRUE}, finite differences (used if \code{jac} is \code{NULL}) step
    backwards where the forward step would cross \code{upper}; otherwise the step is clamped onto
    the bound, the Jacobian column is wrong (zero for a parameter on its upper bound), and such a
    parameter cannot leave the bound (as in earlier versions). Example:
    \code{control = c(nls.lm.control(), backdiff = TRUE)}.
}
 \item{\dots}{Further arguments to be passed to \code{fn} and \code{jac}.}
}
\details{
  Both functions \code{fn} and \code{jac} (if provided) must return
  numeric vectors. Length of the vector returned by \code{fn} must
  not be lower than the length of \code{par}. The vector returned by
  \code{jac} must have length equal to
  \eqn{length(\code{fn}(\code{par}, \dots))\cdot length(\code{par})}{%
       length(\code{fn}(\code{par}, \dots)) * length(\code{par})}.

  The \code{control} argument is a list;  see \code{\link{nls.lm.control}} for
    details.\cr
 
    \bold{Successful completion:}\cr
    The accuracy of \code{nls.lm} is controlled by the convergence
    parameters \code{ftol}, \code{ptol}, and \code{gtol}. These
    parameters are used in tests which make three types of comparisons
    between the approximation \eqn{par} and a solution
    \eqn{par_0}{par0}. \code{nls.lm} terminates when any of the tests
    is satisfied. If any of the convergence parameters is less than
    the machine precision, then \code{nls.lm} only attempts to satisfy
    the test defined by the machine precision. Further progress is not
    usually possible.\cr
    The tests assume that \code{fn} as well as \code{jac} are
    reasonably well behaved.  If this condition is not satisfied, then
    \code{nls.lm} may incorrectly indicate convergence. The validity
    of the answer can be checked, for example, by rerunning
    \code{nls.lm} with tighter tolerances.\cr
    \cr
    \emph{First convergence test.}\cr
    If \eqn{|z|} denotes the Euclidean norm of a vector \eqn{z}, then
    this test attempts to guarantee that
    \deqn{|fvec| < (1 + \code{ftol})\,|fvec_0|,}{%
              |fvec| < (1 + \code{ftol})|fvec0|,}
    where \eqn{fvec_0}{fvec0} denotes the result of \code{fn} function
    evaluated at \eqn{par_0}{par0}. If this condition is satisfied
    with \code{ftol} \eqn{\simeq 10^{-k}}{~ 10^(-k)}, then the final
    residual norm \eqn{|fvec|} has \eqn{k} significant decimal digits
    and \code{info} is set to 1 (or to 3 if the second test is also
    satisfied). MINPACK recommends the square root of the machine
    precision (the default) unless high precision solutions are required, for
    which \code{1e-10} is recommended, see \code{\link{nls.lm.control}}.\cr
    \cr
    \emph{Second convergence test.}\cr
    If \eqn{D} is the diagonal matrix whose entries are defined by the
    array \code{diag}, then this test attempt to guarantee that
        \deqn{|D\,(par - par_0)| < \code{ptol}\,|D\,par_0|,}{%
          |D*(par - par0)| < \code{ptol}|D*par0|,}
	If this condition is satisfied with \code{ptol} \eqn{\simeq
	  10^{-k}}{~ 10^(-k)}, then the larger components of
	\eqn{(D\,par)}{D*par} have \eqn{k} significant decimal digits and
	\code{info} is set to 2 (or to 3 if the first test is also
	satisfied). There is a danger that the smaller components of
	\eqn{(D\,par)}{D*par} may have large relative errors, but if
	\code{diag} is internally set, then the accuracy of the components
	of \eqn{par} is usually related to their sensitivity. MINPACK recommends
	the square root of the machine precision (the default) unless high precision
	solutions are required, for which \code{1e-10} is recommended.\cr
	\cr
	\emph{Third convergence test.}\cr
    This test is satisfied when the cosine of the angle between the
    result of \code{fn} evaluation \eqn{fvec} and any column of the
    Jacobian at \eqn{par} is at most \code{gtol} in absolute value.
    There is no clear relationship between this test and the accuracy
    of \code{nls.lm}, and furthermore, the test is equally well
    satisfied at other critical points, namely maximizers and saddle
    points.  Therefore, termination caused by this test (\code{info} =
    4) should be examined carefully. The recommended value for
    \code{gtol} is zero.\cr
    \cr
  \bold{Unsuccessful completion:}\cr
    Unsuccessful termination of \code{nls.lm} can be due to improper
    input parameters, arithmetic interrupts, an excessive number of
    function evaluations, or an excessive number of iterations. \cr
    \cr
    \emph{Improper input parameters.}\cr
    \code{info} is set to 0 if \eqn{length(\code{par}) = 0}, or
    \eqn{length(fvec) < length(\code{par})}, or \code{ftol} \eqn{< 0},
    or \code{ptol} \eqn{< 0}, or \code{gtol} \eqn{< 0}, or \code{maxfev}
    \eqn{\leq 0}{<= 0}, or \code{factor} \eqn{\leq 0}{<= 0}.\cr
    \cr
    \emph{Arithmetic interrupts.}\cr
    If these interrupts occur in the \code{fn} function during an
    early stage of the computation, they may be caused by an
    unacceptable choice of \eqn{par} by \code{nls.lm}. In this case,
    it may be possible to remedy the situation by rerunning
    \code{nls.lm} with a smaller value of \code{factor}.\cr
    \cr
    \emph{Excessive number of function evaluations.}\cr
    The default is \eqn{100\cdot(length(\code{par}) + 1)}{100*(length(\code{par}) + 1)};
    for difficult problems \eqn{1000\cdot
    (length(\code{par}) + 1)}{1000*(length(\code{par}) + 1)} is recommended. If the
    number of calls to \code{fn} reaches \code{maxfev}, then this
    indicates that the routine is converging very slowly as measured
    by the progress of \eqn{fvec} and \code{info} is set to 5. In this
    case, it may be helpful to force \code{diag} to be internally set.

    \emph{Excessive number of function iterations.}\cr
    The allowed number of iterations defaults to 50, can be increased if
    desired. \cr

    The list returned by \code{nls.lm} has methods 
    for the generic functions \code{\link{coef}},
    \code{\link{deviance}}, \code{\link{df.residual}},
    \code{\link{print}}, \code{\link{residuals}}, \code{\link{summary}},
    \code{\link{confint}},
    and \code{\link{vcov}}.

\bold{Levenberg-Marquardt compared with Gauss-Newton:}\cr
  Both algorithms minimise the residual sum of squares
  \eqn{S(\theta) = \sum_i r_i(\theta)^2}{S(theta) = sum(r(theta)^2)}
  iteratively, by replacing the residuals near the current parameters
  \eqn{\theta}{theta} with their linear approximation
  \eqn{r(\theta + \delta) \approx r(\theta) + J\delta}{r(theta + delta) ~ r(theta) + J delta},
  where \eqn{J} is the Jacobian (the matrix of derivatives of the residuals
  with respect to the parameters). They differ in how the step
  \eqn{\delta}{delta} is chosen.

  \emph{Gauss-Newton}, used by \code{\link{nls}} (default algorithm), takes
  the step that minimises the linearised sum of squares, i.e. it solves
  \deqn{J^T J \, \delta = -J^T r.}{J'J delta = -J'r.}
  Close to the solution this converges fast (quadratically for small
  residuals). Far from it, the linear approximation can be poor and the full
  step may increase \eqn{S}; \code{nls} then halves the step, and stops with
  \sQuote{step factor reduced below minFactor} if that does not help.
  If \eqn{J} is (nearly) rank deficient at any iterate, e.g. because the
  starting values are poor or a model term vanishes, \eqn{J^T J}{J'J} cannot
  be inverted and \code{nls} stops with \sQuote{singular gradient}.
  Its convergence criterion (relative offset) is also undefined for
  zero-residual data, which is why \code{nls} fails on artificial data
  without noise unless \code{scaleOffset} is set in
  \code{\link{nls.control}}.

  \emph{Levenberg-Marquardt}, used by \code{nls.lm} and
  \code{\link{nlsLM}}, adds a damping term:
  \deqn{(J^T J + \lambda D^T D) \, \delta = -J^T r,}{(J'J + lambda D'D) delta = -J'r,}
  with \eqn{\lambda \ge 0}{lambda >= 0} and a diagonal scaling matrix
  \eqn{D}. For \eqn{\lambda \to 0}{lambda -> 0} the step is the Gauss-Newton
  step; for large \eqn{\lambda}{lambda} it is a short step in the
  direction of steepest descent of \eqn{S}. The system can be solved even
  when \eqn{J} is rank deficient, and \eqn{\lambda}{lambda} is adapted
  during the iteration, so the method behaves like steepest descent far from
  the solution (robust) and like Gauss-Newton near it (fast).

  The MINPACK implementation (\enc{Moré}{More}, 1978) formulates this as a
  trust-region method: in each iteration \eqn{\lambda}{lambda} is chosen so
  that the scaled step length \eqn{\|D\delta\|}{||D delta||} does not exceed
  a bound \eqn{\Delta}{Delta}. The step is accepted only if it reduces
  \eqn{S}. The ratio of the actual to the predicted reduction then controls
  \eqn{\Delta}{Delta}: it is enlarged when the linear model predicts well
  and reduced when it does not. The initial bound is \code{factor} times
  \eqn{\|D\theta_0\|}{||D theta0||} (see \code{\link{nls.lm.control}}).
  By default (\code{diag} not given) \eqn{D} contains the column norms of
  \eqn{J}, which makes the algorithm insensitive to the scaling of the
  parameters. The linear systems are solved with a QR decomposition of
  \eqn{J} rather than by forming \eqn{J^T J}{J'J}, which is numerically more
  accurate.

  In practice this means that Levenberg-Marquardt converges from starting
  values for which Gauss-Newton fails, and also for zero-residual data.
  It is still a local method: it finds a local minimum near the starting
  values, which need not be the global one (try several starting values for
  difficult models). It also cannot fix a model that is not identifiable at
  the solution: the standard errors are computed from \eqn{J^T J}{J'J} at the
  solution, as for \code{nls}, and are unavailable if \eqn{J} is rank
  deficient there.
}

\value{
  A list with components:
  \item{par}{The best set of parameters found.}
  \item{hessian}{A symmetric matrix giving an estimate of the Hessian
    at the solution found.}
  \item{fvec}{The result of the last \code{fn} evaluation; that is, the
  residuals. }
  \item{info}{\code{info} is an integer code indicating
    the reason for termination.
    \describe{
      \item{<0}{The number of iterations has reached \code{maxiter}.}
      \item{0}{Improper input parameters.}
    \item{1}{Both actual and predicted relative reductions in the
      sum of squares are at most \code{ftol}.}
    \item{2}{Relative error between two consecutive iterates is
      at most \code{ptol}.}
    \item{3}{Conditions for \code{info} = 1 and \code{info} = 2 both hold.}
    \item{4}{The cosine of the angle between \code{fvec} and any column
      of the Jacobian is at most \code{gtol} in absolute value.}
    \item{5}{Number of calls to \code{fn} has reached \code{maxfev}.}
    \item{6}{\code{ftol} is too small. No further reduction in the sum
      of squares is possible.}
    \item{7}{\code{ptol} is too small. No further improvement in the
      approximate solution \code{par} is possible.}
    \item{8}{\code{gtol} is too small. \code{fvec} is orthogonal to the
      columns of the Jacobian to machine precision.}
  }}
  \item{message}{character string indicating reason for termination}.
  \item{diag}{The result list of \code{diag}. See \bold{Details}.}
  \item{niter}{The number of iterations completed before termination.}
  \item{rsstrace}{The residual sum of squares at each iteration.
    Can be used to check the progress each iteration. }
  \item{deviance}{The sum of the squared residual vector.}
}
\references{
  J.J. Moré, "The Levenberg-Marquardt algorithm: implementation and
  theory," in \emph{Lecture Notes in Mathematics}
  \bold{630}: Numerical Analysis, G.A. Watson (Ed.),
  Springer-Verlag: Berlin, 1978, pp. 105-116.

  Levenberg, K. (1944) A method for the solution of certain non-linear
  problems in least squares. \emph{Quarterly of Applied Mathematics}
  \bold{2}, 164--168.

  Marquardt, D. W. (1963) An algorithm for least-squares estimation of
  nonlinear parameters. \emph{Journal of the Society for Industrial and
  Applied Mathematics} \bold{11}, 431--441.

  Bates, D. M. and Watts, D. G. (1988) \emph{Nonlinear Regression Analysis
  and Its Applications}, Wiley (Gauss-Newton algorithm and \code{nls}).
}
\note{
  The public domain FORTRAN sources of MINPACK package by J.J. Moré,
  implementing the Levenberg-Marquardt algorithm were downloaded from
  \url{https://netlib.org/minpack/}. They are unchanged except that, since
  version 1.3-1, \code{lmdif} and \code{fdjac2} receive the upper bounds,
  so that finite differences step backwards at an upper bound.
  The contents of this manual page are largely extracted from
  the comments of MINPACK sources.
}

\seealso{\code{\link{optim}}, \code{\link{nls}}, \code{\link{nls.lm.control}}}

\examples{

###### example 1

## values over which to simulate data 
x <- seq(0,5,length=100)

## model based on a list of parameters 
getPred <- function(parS, xx) parS$a * exp(xx * parS$b) + parS$c 

## parameter values used to simulate data
pp <- list(a=9,b=-1, c=6) 

## simulated data, with noise  
simDNoisy <- getPred(pp,x) + rnorm(length(x),sd=.1)
 
## plot data
plot(x,simDNoisy, main="data")

## residual function 
residFun <- function(p, observed, xx) observed - getPred(p,xx)

## starting values for parameters  
parStart <- list(a=3,b=-.001, c=1)

## perform fit 
nls.out <- nls.lm(par=parStart, fn = residFun, observed = simDNoisy,
xx = x, control = nls.lm.control(nprint=1))

## plot model evaluated at final parameter estimates  
lines(x,getPred(as.list(coef(nls.out)), x), col=2, lwd=2)

## summary information on parameter estimates
summary(nls.out) 

###### example 2 

## function to simulate data 
f <- function(TT, tau, N0, a, f0) {
    expr <- expression(N0*exp(-TT/tau)*(1 + a*cos(f0*TT)))
    eval(expr)
}

## helper function for an analytical gradient 
j <- function(TT, tau, N0, a, f0) {
    expr <- expression(N0*exp(-TT/tau)*(1 + a*cos(f0*TT)))
    c(eval(D(expr, "tau")), eval(D(expr, "N0" )),
      eval(D(expr, "a"  )), eval(D(expr, "f0" )))
}

## values over which to simulate data 
TT <- seq(0, 8, length=501)

## parameter values underlying simulated data  
p <- c(tau = 2.2, N0 = 1000, a = 0.25, f0 = 8)

## get data 
Ndet <- do.call("f", c(list(TT = TT), as.list(p)))
## with noise
N <- Ndet +  rnorm(length(Ndet), mean=Ndet, sd=.01*max(Ndet))

## plot the data to fit
par(mfrow=c(2,1), mar = c(3,5,2,1))  
plot(TT, N, bg = "black", cex = 0.5, main="data")

## define a residual function 
fcn     <- function(p, TT, N, fcall, jcall)
    (N - do.call("fcall", c(list(TT = TT), as.list(p))))

## define analytical expression for the gradient 
fcn.jac <- function(p, TT, N, fcall, jcall) 
    -do.call("jcall", c(list(TT = TT), as.list(p)))

## starting values 
guess <- c(tau = 2.2, N0 = 1500, a = 0.25, f0 = 10)

## to use an analytical expression for the gradient found in fcn.jac
## uncomment jac = fcn.jac
out <- nls.lm(par = guess, fn = fcn, jac = fcn.jac,
              fcall = f, jcall = j,
              TT = TT, N = N, control = nls.lm.control(nprint=1))

## get the fitted values 
N1 <- do.call("f", c(list(TT = TT), out$par))   

## add a blue line representing the fitting values to the plot of data 
lines(TT, N1, col="blue", lwd=2)

## add a plot of the log residual sum of squares as it is made to
## decrease each iteration; note that the RSS at the starting parameter
## values is also stored
plot(1:(out$niter+1), log(out$rsstrace), type="b",
main="log residual sum of squares vs. iteration number",
xlab="iteration", ylab="log residual sum of squares", pch=21,bg=2) 

## get information regarding standard errors
summary(out) 

}
\keyword{nonlinear}
\keyword{optimize}
\keyword{regression}

