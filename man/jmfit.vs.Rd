\name{jmfit.vs}
\alias{jmfit.vs}
\alias{print.jmfit.vs}
\alias{summary.jmfit.vs}
\alias{print.summary.jmfit.vs}
\title{Penalized Variable Selection for Joint AFT Survival Models}
\description{
\code{jmfit.vs} performs penalized variable selection (LASSO, SCAD, or HL)
for bivariate log-normal accelerated failure time (AFT) joint survival models
(\code{RespDist = "AFT"} + \code{"AFT"}) with a shared Gaussian cluster random
effect, selecting the tuning parameter via h-likelihood BIC.
}
\usage{
jmfit.vs(jm1, data, jm2 = NULL, data2 = NULL,
         penalty = c("LASSO", "SCAD", "HL"), lambda = NULL,
         a = 3.7, b = 30, penalize.intercept = FALSE, standardize = FALSE,
         init = c("auto", "unpenalized"), B = NULL, v = NULL, theta = NULL,
         zero.tol = 1e-4, Maxiter = 200)

\method{print}{jmfit.vs}(x, digits = 5, ...)

\method{summary}{jmfit.vs}(object, ...)

\method{print}{summary.jmfit.vs}(x, digits = 5, ...)
}
\arguments{
  \item{jm1}{first \code{jointmodeling} object with \code{RespDist = "AFT"} and \code{Link = "log"}.}
  \item{data}{data frame for \code{jm1} (or \code{jm2} under the legacy calling convention \code{jmfit.vs(jm1, jm2, data1, data2, ...)}).}
  \item{jm2}{second \code{jointmodeling} object with \code{RespDist = "AFT"} and \code{Link = "log"}.}
  \item{data2}{data frame corresponding to \code{jm2}.}
  \item{penalty}{character string specifying the penalty: \code{"LASSO"}, \code{"SCAD"}, or \code{"HL"} (case-insensitive).}
  \item{lambda}{numeric vector of non-negative tuning parameter values; if \code{NULL}, a penalty-specific default grid is used (\code{seq(0, 0.05, by = 0.002)} for LASSO, \code{seq(0, 0.1, by = 0.005)} for SCAD, and \code{seq(0.002, 0.1, length.out = 50)} for HL). For HL, penalization increases as \code{lambda -> 0+}; \code{lambda = 0} is treated as an unpenalized boundary with a warning.}
  \item{a}{numeric scalar (\code{> 2}), concavity parameter for SCAD; default \code{3.7}.}
  \item{b}{numeric scalar (\code{> 0}), shape parameter for HL; default \code{30}.}
  \item{penalize.intercept}{logical; if \code{FALSE} (default), intercepts are left unpenalized.}
  \item{standardize}{logical; if \code{TRUE}, non-intercept predictors are standardized prior to penalization and estimates and sandwich standard errors are back-transformed to the original scale.}
  \item{init}{initialization strategy: \code{"auto"} (default: unpenalized fit for LASSO; BIC-optimal LASSO fit for SCAD and HL) or \code{"unpenalized"}.}
  \item{B}{optional numeric vector of initial fixed-effect coefficients (length \code{p1 + p2}, on the original covariate scale).}
  \item{v}{optional numeric vector of initial cluster random effects (length \code{q}).}
  \item{theta}{optional numeric vector of length 4 giving initial dispersion parameters \code{c(phi1, phi2, alpha, gamma)} with \code{phi1, phi2, alpha > 0}.}
  \item{zero.tol}{non-negative numeric threshold below which penalized coefficients are pruned to exact zero after convergence; default \code{1e-4}. Setting \code{zero.tol = 0} disables post-convergence pruning.}
  \item{Maxiter}{integer, maximum number of outer iterations per \code{lambda}; default \code{200}.}
  \item{x}{a fitted object of class \code{"jmfit.vs"} or \code{"summary.jmfit.vs"}.}
  \item{object}{a fitted object of class \code{"jmfit.vs"}.}
  \item{digits}{numeric, number of digits for printing; default \code{5}.}
  \item{...}{further arguments passed to or from other methods.}
}
\value{
An object of class \code{"jmfit.vs"} containing fixed-effect estimates and
sandwich standard errors (\code{F.Est}), dispersion estimates (\code{D.Est}),
implied latent log-event-time correlation (\code{correlation}), cluster random
effects and standard errors (\code{V.Est}, \code{V.SE}), the full sandwich
covariance matrix (\code{cov.beta}), optimal tuning parameter
(\code{lambda.opt}), h-likelihood BIC (\code{BIC}, using effective sample size
\eqn{(n_1 + n_2) / 2}), effective degrees of freedom (\code{df.eff}), marginal
Laplace log-likelihood (\code{p.vh}), likelihood summary (\code{h.like}),
tuning-grid diagnostics (\code{path}, \code{path.beta}), selected covariate
names per submodel (\code{selected}), inner-Hessian indefiniteness indicator
(\code{inner.indef}), and convergence/model metadata.
}
\seealso{
\code{\link{jmfit}}, \code{\link{mlmfit.vs}}, \code{\link{jointmodeling}}, \code{\link{frailty.vs}}
}
\references{
Hao, L., and Ha, I. D. (2026). Penalized Variable Selection for Joint AFT
Random-Effect Model With Clustered Competing-Risks Data.
\emph{Pharmaceutical Statistics}, 25, e70084.
\doi{10.1002/pst.70084}
}
\examples{
data(bladder, package = "frailtyHL")
bl <- subset(bladder, surtime > 0)
bl$ev1 <- as.integer(bl$status == 1L)
bl$ev2 <- as.integer(bl$status == 2L)
jm1 <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, ev1) ~ CHEMO + AGE + SEX + (1 | center),
  RandDist = "gaussian"
)
jm2 <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, ev2) ~ CHEMO + AGE + SEX + (1 | center),
  RandDist = "gaussian"
)
fit_vs <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl,
                   penalty = "LASSO", lambda = c(0, 0.01, 0.02))
summary(fit_vs)
}
