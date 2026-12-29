\name{jmfit}
\alias{jmfit}
\alias{print.jmfit}
\alias{summary.jmfit}
\alias{print.summary.jmfit}
\title{Joint Modelling of Longitudinal and Time-to-Event Data}
\description{
\code{jmfit} fits joint models using h-likelihood, including longitudinal and
time-to-event models (with or without competing risks), bivariate survival
frailty models (\code{RespDist = "FM"} + \code{"FM"}), and bivariate
log-normal accelerated failure time (AFT) models (\code{RespDist = "AFT"} +
\code{"AFT"}) with a shared cluster random effect.
}
\usage{
jmfit(jm1, data, jm2 = NULL, data2 = NULL, Maxiter = 200)

\method{print}{jmfit}(x, digits = 5, ...)

\method{summary}{jmfit}(object, ...)

\method{print}{summary.jmfit}(x, digits = 5, ...)
}
\arguments{
  \item{jm1}{for longitudinal + survival models, a list of 2 or 3 \code{jointmodeling} objects; for bivariate survival (\code{"FM"} + \code{"FM"} or \code{"AFT"} + \code{"AFT"}) models, the first \code{jointmodeling} object.}
  \item{data}{for longitudinal + survival models, a list of two data frames \code{list(data_conti, data_surv)}; for bivariate survival models, a data frame for \code{jm1} (or \code{jm2} under the legacy calling convention \code{jmfit(jm1, jm2, data1, data2)}).}
  \item{jm2}{for bivariate survival models, the second \code{jointmodeling} object (\code{RespDist = "FM"} or \code{"AFT"}).}
  \item{data2}{for bivariate survival models, a data frame corresponding to \code{jm2}.}
  \item{Maxiter}{numeric, maximum number of iterations.}
  \item{x}{a fitted object of class \code{"jmfit"} or \code{"summary.jmfit"}.}
  \item{object}{a fitted object of class \code{"jmfit"}.}
  \item{digits}{numeric, number of digits for printing; default \code{5}.}
  \item{...}{further arguments passed to or from other methods.}
}
\value{
An object of class \code{"jmfit"} containing fixed-effect estimates
(\code{F.Est}), dispersion estimates (\code{D.Est}), cluster random-effect
estimates (\code{V.Est}), convergence metadata (\code{iter},
\code{convergence}, \code{converged}), and model metadata (\code{model},
\code{formulas}, \code{submodel_p}). Bivariate survival models additionally
return \code{h.like} and \code{aic}; bivariate AFT models
(\code{RespDist = "AFT"} + \code{"AFT"}) also return cluster random-effect
standard errors (\code{V.SE}), the implied correlation between latent log
event times (\code{correlation}), and optimization diagnostics
(\code{convergence_status}, \code{boundary_active}, \code{raw_grad_inf},
\code{proj_grad_inf}, \code{hessian_min_eig}, and \code{separation_suspected}).
}
\seealso{
\code{\link{jointmodeling}}, \code{\link{jmfit.vs}}
}
\references{
Ha, I. D., Jeong, J., and Lee, Y. (2017). \emph{Statistical Modelling of
Survival Data with Random Effects}. Springer.

Hao, L., Ha, I. D., Jeong, J., and Lee, Y. (2024). Joint AFT random-effect
modeling approach for clustered competing-risks data. \emph{Journal of
Statistical Computation and Simulation}, 94(10), 2114--2142.
}
\examples{
data(bladder, package = "frailtyHL")
bl <- subset(bladder, surtime > 0)
bl$ev1 <- as.integer(bl$status == 1L)
bl$ev2 <- as.integer(bl$status == 2L)
jm1 <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, ev1) ~ CHEMO + AGE + (1 | center),
  RandDist = "gaussian"
)
jm2 <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, ev2) ~ CHEMO + AGE + (1 | center),
  RandDist = "gaussian"
)
fit <- jmfit(jm1, bl, jm2 = jm2, data2 = bl)
summary(fit)
}
