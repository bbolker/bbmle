\name{mle2.options}
\alias{mle2.options}
\title{Options for maximum likelihood estimation}
\description{
  Query or set MLE parameters
}
\usage{
mle2.options(...)
}
\arguments{
  \item{\dots}{names of arguments to query,
    or a list of values to set}
}
\details{
  \describe{
    \item{optim.method}{name of optimization method (default
      \code{"BFGS"}, unlike \code{\link{optim}} which defaults to
      \code{"Nelder-Mead"}; see \code{\link{optim}} for choices, or
      \code{\link[optimx]{optimx}} when \code{optimizer = "optimx"})}
    \item{confint}{name of confidence interval method: choices
      are "spline", "uniroot", "hessian" corresponding
      to spline inversion, attempt to find best answer via uniroot,
      information-matrix approximation (default \code{"spline"})}
    \item{optimizer}{optimization function to use by default
      (default \code{"optim"}; choices: \code{"optim"}, \code{"nlm"},
      \code{"nlminb"}, \code{"constrOptim"}, \code{"optimx"},
      \code{"optimize"}/\code{"optimise"}, \code{"user"})}
}
}
\value{
  Values of queried parameters, or (invisibly) the full list of parameters
}
\seealso{
  \code{\link{mle2}}, \code{\link{mle2-class}}
}
\keyword{models}
