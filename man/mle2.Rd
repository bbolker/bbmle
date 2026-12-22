\name{mle2}
\alias{mle2}
\alias{mle}
\alias{calc_mle2_function}
\title{Maximum Likelihood Estimation}
\description{
  Estimate parameters by the method of maximum likelihood.
}
\usage{
mle2(minuslogl, start, method, optimizer,
    fixed = NULL, data=NULL,
    subset=NULL,
default.start=TRUE, eval.only = FALSE, vecpar=FALSE,
parameters=NULL,
parnames=NULL,
skip.hessian=FALSE,
hessian.method = c("numDeriv", "optimHess"),
hessian.opts=NULL,
use.ginv=TRUE,
trace=FALSE,
browse_obj=FALSE,
gr=NULL,
optimfun,
namedrop_args=TRUE,
\dots)
calc_mle2_function(formula,parameters, links, start,
   parnames, use.deriv=FALSE, data=NULL,trace=FALSE)
}
\arguments{
  \item{minuslogl}{Function to calculate negative log-likelihood,
  or a formula}
  \item{start}{Named list. Initial values for optimizer}
  \item{method}{Optimization method to use. Defaults to
    \code{mle2.options("optim.method")} (which is \code{"BFGS"} by
    default; note that \code{\link{optim}} itself defaults to
    \code{"Nelder-Mead"}). Passed to \code{\link{optim}},
    \code{\link{constrOptim}}, \code{\link[optimx]{optimx}} (where it
    may be a character vector of methods), or \code{optimfun} (when
    \code{optimizer = "user"}), and ignored by \code{\link{nlm}},
    \code{\link{nlminb}}, and \code{\link{optimize}}.}
  \item{optimizer}{Optimization function to use. Defaults to
    \code{mle2.options("optimizer")} (\code{"optim"} by default).
    Currently available choices are \code{"optim"}, \code{"nlm"},
    \code{"nlminb"}, \code{"constrOptim"}, \code{"optimx"},
    \code{"optimize"} (or \code{"optimise"}), and \code{"user"} (which
    calls the user-supplied function \code{optimfun}). If
    \code{"optimx"} is used, the \code{optimx} package must be
    explicitly loaded with \code{\link{library}} or
    \code{\link{require}}. (\emph{Warning:} Options other than the
    default may be poorly tested, use with caution.)
  }
  \item{fixed}{Named list.  Parameter values to keep fixed during
    optimization.}
  \item{data}{list of data to pass to negative log-likelihood function: must
    be specified if \code{minuslogl} is specified as a formula}
  \item{subset}{logical vector for subsetting data (STUB)}
  \item{default.start}{Logical: allow default values of \code{minuslogl}
    as starting values?}
  \item{eval.only}{Logical: return value of \code{minuslogl(start)}
    rather than optimizing}
  \item{vecpar}{Logical: is first argument a vector of all parameters?
    (For compatibility with \code{\link{optim}}.)
  If \code{vecpar} is \code{TRUE}, then you should use
  \code{\link{parnames}} to define the parameter names for the
  negative log-likelihood function.}
  \item{parameters}{List of linear models for parameters.
    \emph{MUST BE SPECIFIED IN THE SAME ORDER as the start vector
      (this is a bug/restriction that I hope to fix soon, but in
      the meantime beware)}}
  \item{links}{(unimplemented) specify transformations of parameters}
  \item{parnames}{List (or vector?) of parameter names}
  \item{gr}{gradient function}
  \item{\dots}{Further arguments to pass to optimizer}
  \item{formula}{a formula for the likelihood (see Details)}
  \item{trace}{Logical: print parameter values tested?}
  \item{browse_obj}{Logical: drop into browser() within the objective function?}
  \item{skip.hessian}{Bypass Hessian calculation?}
  \item{hessian.method}{Method for Hessian computation: "numDeriv" =
    \code{numDeriv::hessian()}, "optimHess" = \code{stats::optimHess}}
  \item{hessian.opts}{Options for Hessian calculation, passed through to
    the \code{\link[numDeriv]{hessian}} function}
  \item{use.ginv}{Use generalized inverse (\code{\link[MASS]{ginv}}) to
    compute approximate variance-covariance}
  \item{optimfun}{User-supplied optimization function, used when
    \code{optimizer = "user"}. Called with arguments \code{par},
    \code{fn}, \code{method}, \code{hessian = FALSE}, \code{gr},
    \code{control}, \code{lower}, \code{upper}, and any additional
    arguments passed via \code{\dots}; \code{optimfun} should accept
    \code{\dots} to ignore unused arguments. It must return a list
    containing at least \code{par} (parameter vector; names are
    restored from \code{start} if missing), \code{value} (minimum
    objective value), and \code{convergence} (integer code, \code{0}
    for success; an optional \code{message} element is used in
    convergence warnings).}
  \item{use.deriv}{(experimental, not yet implemented): construct symbolic
    derivatives based on formula?}
  \item{namedrop_args}{hack: drop names in sub-lists occurring in data?}
 }
 \section{Warning}{Do not use a higher-level variable named \code{.i} in
   \code{parameters} -- this is reserved for internal use.
 }
\details{
  By default, the \code{\link{optim}} optimizer (with
  \code{method = "BFGS"}, as set by \code{\link{mle2.options}}) is used
  to find the minimum of the negative log-likelihood.  An approximate
  covariance matrix for the parameters is obtained by inverting the
  Hessian matrix at the optimum.

  The \code{minuslogl} argument can also specify a formula,
  rather than an objective function, of the
  form \code{x~ddistn(param1,...,paramn)}.  In this case
  \code{ddistn} is taken to be a probability or density
  function, which must have (literally) \code{x} as its
  first argument (although this argument may be interpreted as
  a matrix of multivariate responses) and which must have
  a \code{log} argument that can be used to specify the
  log-probability or log-probability-density is required.
  If a formula is specified, then \code{parameters} can contain
  a list of linear models for the parameters.

  If a formula is given and non-trivial linear models are given
  in \code{parameters} for some of the variables, then
  model matrices will be generated using \code{model.matrix}.
  \code{start} can be given:
  \itemize{
    \item as a list containing lists, with each list corresponding
    to the starting values for a particular parameter;
    \item just for the higher-level parameters, in which case
    all of the additional parameters generated by \code{model.matrix}
    will be given starting values of zero (unless a no-intercept
    formula with \code{-1} is specified, in which case all the
    starting values for that parameter will be set equal)
    \item (to be implemented!) as an exhaustive (flat) list
    of starting values (in the order given by \code{model.matrix})
  }
  
  The \code{trace} argument applies only when a formula is specified.
  If you specify a function, you can build in your own \code{print()}
  or \code{cat()} statement to trace its progress.  (You can also
  specify a value for \code{trace} as part of a \code{control}
  list for \code{optim()}: see \code{\link{optim}}.)

  The \code{skip.hessian} argument is useful if the function is
  crashing with a "non-finite finite difference value" error when trying
  to evaluate the Hessian, but will preclude many subsequent
  confidence interval calculations.  (You will know the Hessian
  is failing if you use \code{method="Nelder-Mead"} and still
  get a finite-difference error.)
  
  If convergence fails, see the manual page of the
  relevant optimizer (\code{\link{optim}} by default,
  but possibly \code{\link{nlm}}, \code{\link{nlminb}},
  \code{\link[optimx]{optimx}}, \code{\link{constrOptim}},
  or the user-supplied \code{optimfun}
  if you have set the value of \code{optimizer})
  for the meanings of the error codes/messages.
}
\value{
  An object of class \code{"mle2"}.
}
\note{
  Note that the \code{minuslogl} function should
  return the negative log-likelihood, -log L (not
  the log-likelihood, log L, nor the deviance, -2 log L). It
  is the user's responsibility
  to ensure that the likelihood is correct, and that
  asymptotic likelihood inference is valid (e.g.
  that there are "enough" data and that the
  estimated parameter values do not lie on the
  boundary of the feasible parameter space).

  If \code{lower}, \code{upper}, \code{control$parscale},
  or \code{control$ndeps} are specified for \code{optim}
  fits, they must be named vectors.

  The requirement that \code{data} be specified when using
  the formula interface is relatively new: it saves many
  headaches on the programming side when evaluating the
  likelihood function later on (e.g. for profiling or
  constructing predictions).  Since \code{data.frame} uses
  the names of its arguments as column names by default, it
  is probably the easiest way to package objects that are
  lying around in the global workspace for use in \code{mle2}
  (provided they are all of the same length).

  When \code{optimizer} is set to "optimx" and multiple
  optimization methods are used (i.e. the \code{methods}
  argument has more than one element, or \code{all.methods=TRUE}
  is set in the control options), the best (minimum
  negative log-likelihood) solution will be saved,
  regardless of reported convergence status
  (and future operations such as profiling on the fit
  will only use the method that found the best result).
  
}
\seealso{
  \code{\link{mle2-class}}
}
\examples{
x <- 0:10
y <- c(26, 17, 13, 12, 20, 5, 9, 8, 5, 4, 8)
d <- data.frame(x,y)

## in general it is best practice to use the `data' argument,
##  but variables can also be drawn from the global environment
LL <- function(ymax=15, xhalf=6)
    -sum(stats::dpois(y, lambda=ymax/(1+x/xhalf), log=TRUE))
## uses default parameters of LL
(fit <- mle2(LL))
fit1F <- mle2(LL, fixed=list(xhalf=6))
coef(fit1F)
coef(fit1F,exclude.fixed=TRUE)

(fit0 <- mle2(y~dpois(lambda=ymean),start=list(ymean=mean(y)),data=d))
anova(fit0,fit)
summary(fit)
logLik(fit)
vcov(fit)
p1 <- profile(fit)
plot(p1, absVal=FALSE)
confint(fit)

## use bounded optimization
## the lower bounds are really > 0, but we use >=0 to stress-test
## profiling; note lower must be named
(fit1 <- mle2(LL, method="L-BFGS-B", lower=c(ymax=0, xhalf=0)))
p1 <- profile(fit1)

plot(p1, absVal=FALSE)
## a better parameterization:
LL2 <- function(lymax=log(15), lxhalf=log(6))
    -sum(stats::dpois(y, lambda=exp(lymax)/(1+x/exp(lxhalf)), log=TRUE))
(fit2 <- mle2(LL2))
plot(profile(fit2), absVal=FALSE)
exp(confint(fit2))
vcov(fit2)
cov2cor(vcov(fit2))

mle2(y~dpois(lambda=exp(lymax)/(1+x/exp(lhalf))),
   start=list(lymax=0,lhalf=0),
   data=d,
   parameters=list(lymax~1,lhalf~1))

## custom optimization function via optimizer = "user"
nlminb_wrap <- function(par, fn, lower = -Inf, upper = Inf,
                        control = list(), ...) {
  res <- nlminb(start = par, objective = fn,
                lower = lower, upper = upper, control = control)
  list(par = res$par, value = res$objective,
       convergence = res$convergence, message = res$message)
}
(fit_user <- mle2(LL, optimizer = "user", optimfun = nlminb_wrap,
                  lower = c(ymax = 1e-7, xhalf = 1e-7)))

\dontrun{
## try bounded optimization with nlminb and constrOptim
(fit1B <- mle2(LL, optimizer="nlminb", lower=c(lymax=1e-7, lhalf=1e-7)))
p1B <- profile(fit1B)
confint(p1B)
(fit1C <- mle2(LL, optimizer="constrOptim", ui = c(lymax=1,lhalf=1), ci=2,
   method="Nelder-Mead"))

set.seed(1001)
lymax <- c(0,2)
lhalf <- 0
x <- sort(runif(200))
g <- factor(sample(c("a","b"),200,replace=TRUE))
y <- rnbinom(200,mu=exp(lymax[g])/(1+x/exp(lhalf)),size=2)
d2 <- data.frame(x,g,y)

fit3 <- mle2(y~dnbinom(mu=exp(lymax)/(1+x/exp(lhalf)),size=exp(logk)),
    parameters=list(lymax~g),data=d2,
    start=list(lymax=0,lhalf=0,logk=0))
}
}
\keyword{models}

