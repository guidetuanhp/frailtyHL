\name{mlmfit}
\alias{mlmfit}
\alias{print.mlmfit}
\alias{summary.mlmfit}
\alias{print.summary.mlmfit}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Accelerated Failure Time (AFT) Models with Random Effects}
\description{mlmfit is used to fit linear mixed models with censoring 
by using h-likelihood.}
\usage{
mlmfit(jm1, data, weights, subset, na.action, Maxiter = 200, mord = 0, dord = 1)

\method{print}{mlmfit}(x, digits = 5, ...)

\method{summary}{mlmfit}(object, ...)

\method{print}{summary.mlmfit}(x, digits = 5, ...)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{jm1}{This option requires \code{jointmodeling} object which specifies the AFT random-effect model.}
  \item{data}{dataframe containing the variables used in the jm1}
    \item{weights}{Vector of case weights.}
  \item{subset}{Expression indicating which subset of the rows of data should be used in the fit.
All observations are included by default.}
  \item{na.action}{A missing-data filter function.}
  \item{Maxiter}{numeric, maximum number of iterations}
  \item{mord}{order of Laplace approximation for mean parameters (0 or 1); default=0.}
  \item{dord}{order of Laplace approximation for dispersion components; default=1.}
  \item{x}{a fitted object of class \code{"mlmfit"} or \code{"summary.mlmfit"}.}
  \item{object}{a fitted object of class \code{"mlmfit"}.}
  \item{digits}{numeric, number of digits for printing; default=5.}
  \item{...}{further arguments passed to or from other methods.}
}
\seealso{
\code{\link{mlmfit.vs}}, \code{\link{jointmodeling}}, \code{\link{jmfit.vs}}
}
