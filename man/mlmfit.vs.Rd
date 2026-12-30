\name{mlmfit.vs}
\alias{mlmfit.vs}
\alias{print.mlmfit.vs}
\alias{summary.mlmfit.vs}
\alias{print.summary.mlmfit.vs}
\title{Penalized Variable Selection for AFT Random-Effects Models}
\description{
\code{mlmfit.vs} performs penalized variable selection (LASSO, SCAD, or HL)
for univariate 1-random-effect and multilevel 2-random-effect (nested or
crossed) log-normal accelerated failure time (AFT) models using penalized
h-likelihood and h-likelihood BIC tuning (Park and Ha, 2019).
}
\usage{
mlmfit.vs(jm1, data,
          penalty = c("LASSO", "SCAD", "HL"), lambda = NULL,
          a = 3.7, b = 30, penalize.intercept = FALSE, standardize = FALSE,
          init = c("auto", "unpenalized"), B = NULL, v = NULL, theta = NULL,
          zero.tol = 1e-4, Maxiter = 200)

\method{print}{mlmfit.vs}(x, digits = 5, ...)

\method{summary}{mlmfit.vs}(object, ...)

\method{print}{summary.mlmfit.vs}(x, digits = 5, ...)
}
\arguments{
  \item{jm1}{a \code{jointmodeling} object with \code{Model = "mean"}, \code{RespDist = "AFT"}, \code{Link = "log"}, and \code{RandDist = "gaussian"} specifying a right-censored \code{Surv(time, status)} formula with 1 or 2 random-effect terms (including nested \code{(1 | g1/g2)} or crossed \code{(1 | g1) + (1 | g2)}).}
  \item{data}{data frame containing the variables in \code{jm1}.}
  \item{penalty}{character string specifying the penalty: \code{"LASSO"}, \code{"SCAD"}, or \code{"HL"} (case-insensitive).}
  \item{lambda}{numeric vector of non-negative tuning parameter values; if \code{NULL}, a penalty-specific default grid is used (\code{seq(0, 0.05, by = 0.002)} for LASSO, \code{seq(0, 0.1, by = 0.005)} for SCAD, and \code{seq(0.002, 0.1, length.out = 50)} for HL). For HL, penalization increases as \code{lambda -> 0+}; \code{lambda = 0} is evaluated as an unpenalized boundary with a warning.}
  \item{a}{numeric scalar (\code{> 2}), concavity parameter for SCAD; default \code{3.7}.}
  \item{b}{numeric scalar (\code{> 0}), shape parameter for HL; default \code{30}.}
  \item{penalize.intercept}{logical; if \code{FALSE} (default), the intercept is left unpenalized.}
  \item{standardize}{logical; if \code{TRUE}, non-intercept predictors are standardized prior to penalization and estimates and sandwich standard errors are back-transformed to the original scale.}
  \item{init}{initialization strategy: \code{"auto"} (default: unpenalized Step 0 fit for LASSO; BIC-optimal LASSO warm-start for SCAD and HL) or \code{"unpenalized"} (Park and Ha Step 0 unpenalized initialization for all penalties).}
  \item{B}{optional numeric vector of initial fixed-effect coefficients (length \code{p}, on the original covariate scale).}
  \item{v}{optional numeric vector of initial random effects (length \code{q1} for 1-RE, or \code{q1 + q2} for 2-RE).}
  \item{theta}{optional positive numeric vector of initial dispersion parameters: \code{c(alpha_h, phi_h)} for 1-RE or \code{c(alpha1_h, alpha2_h, phi_h)} for 2-RE.}
  \item{zero.tol}{non-negative numeric threshold below which penalized coefficients are pruned to exact zero; default \code{1e-4}. Setting \code{zero.tol = 0} disables pruning.}
  \item{Maxiter}{integer, maximum number of iterations per \code{lambda}; default \code{200}.}
  \item{x}{a fitted object of class \code{"mlmfit.vs"} or \code{"summary.mlmfit.vs"}.}
  \item{object}{a fitted object of class \code{"mlmfit.vs"}.}
  \item{digits}{numeric, number of digits for printing; default \code{5}.}
  \item{...}{further arguments passed to or from other methods.}
}
\value{
An object of class \code{"mlmfit.vs"} containing fixed-effect estimates and
sandwich standard errors (\code{F.Est}), dispersion estimates (\code{D.Est}:
\code{alpha_h, phi_h} for 1-RE or \code{alpha1_h, alpha2_h, phi_h} for 2-RE),
random-effect estimates (\code{V.Est}), sandwich covariance matrix
(\code{cov.beta}), penalty settings (\code{penalty}, \code{lambda.opt},
\code{a}, \code{b}, \code{penalize.intercept}, \code{standardize}),
h-likelihood BIC (\code{BIC}), effective degrees of freedom (\code{df.eff}),
marginal Laplace log-likelihood (\code{p.vh}), likelihood summary
(\code{h.like}), tuning-grid path diagnostics (\code{path}, \code{path.beta}),
character vector of selected covariate names (\code{selected}), and
convergence/model metadata (\code{iter}, \code{convergence}, \code{converged},
\code{formula}, \code{nrand}, \code{model}).
}
\seealso{
\code{\link{mlmfit}}, \code{\link{jmfit.vs}}, \code{\link{jointmodeling}}, \code{\link{frailty.vs}}
}
\references{
Park, E., and Ha, I. D. (2019). Penalized variable selection for accelerated
failure time models with random effects.
\emph{Statistics in Medicine}, 38(5), 878--892.
\doi{10.1002/sim.8023}
}
\examples{
data(bladder, package = "frailtyHL")
bl <- subset(bladder, surtime > 0)
bl$ev1 <- as.integer(bl$status == 1L)
jm1 <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, ev1) ~ CHEMO + AGE + SEX + (1 | center),
  RandDist = "gaussian"
)
fit_vs <- mlmfit.vs(jm1, bl, penalty = "LASSO", lambda = c(0, 0.01, 0.02))
summary(fit_vs)
}
