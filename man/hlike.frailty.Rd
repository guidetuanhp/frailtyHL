\name{hlike.frailty}
\alias{hlike.frailty}
\alias{print.hlike}
\alias{summary.hlike}
\alias{print.summary.hlike}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Competing Risk Frialty Models using H-Likelihood}
\description{Perform hierarchical likelihood estimation of the univariate frailty model, cause-specific frailty
model and subhazard frailty model. Assuming either a univariate normal or multivariate
normal distribution for the random effects V, where different covariance structures can be
assumed for the multivariate normal distribution.
}
\usage{
hlike.frailty(formula, data, inits, order = 1, frailty.cov = "none", subHazard = FALSE, 
failcode = 1, alpha = 0.05, MAX.ITER = 100, TOL = 1e-06, ipcw.left = FALSE)

\method{print}{hlike}(x, digits = 4L, ...)

\method{summary}{hlike}(object, ...)

\method{print}{summary.hlike}(x, digits = 4L, ...)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{left-hand side is a CmpRsk object (see details), right-hand
side is predictors (currently limited to numeric main effects), must
include a cluster term that identifies the cluster variable.
}
  \item{data}{dataframe containing the variables used in the formula}
  \item{inits}{list of initial values, three named components: beta, v and theta}
  \item{order}{numeric, order of the Laplace approximation, 0=no order, 1=first-order,
2=second-order; second-order only applies to models with a univariate
normal distribution}
  \item{frailty.cov}{character string "none", "independent" or
"unstructured" specifying the covariance structure for a multivariate
normal distribution; "none" indicates univariate normal distribution}
  \item{subHazard}{logical, if TRUE fits the subhazard frailty model}
  \item{failcode}{numeric, event cause code of interest when fitting a subhazard model; default=1}
  \item{alpha}{numeric, 100(1-alpha) percent confidence intervals}
  \item{MAX.ITER}{numeric, maximum number of iterations}
  \item{TOL}{numeric, tolerance limit}
  \item{ipcw.left}{logical, if TRUE uses left-continuous IPCW censoring weights; default=FALSE}
  \item{x}{a fitted object of class \code{"hlike"} or \code{"summary.hlike"}}
  \item{object}{a fitted object of class \code{"hlike"}}
  \item{digits}{numeric, number of digits for printing; default=4}
  \item{...}{further arguments passed to or from other methods}
}
