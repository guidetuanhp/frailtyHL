\name{frailtyHL-package}
\alias{frailtyHL-package}
\docType{package}
\title{H-likelihood Approach for Frailty Models}
\description{The frailtyHL package fits frailty models which are Cox's proportional hazards models incorporating
random effects. The function implements the h-likelihood estimation procedures. For the frailty
distribution lognormal and gamma are allowed. The h-likelihood uses the Laplace approximation
when the numerical integration is intractable, giving a statistically efficient estimation in frailty
models. (Ha, Lee and Song, 2001; Ha and Lee, 2003, 2005; Lee, Nelder and Pawitan, 2017; Ha, Jeong and Lee, 2017).
This package handles various random-effect survival models such as time-dependent frailties,
competing-risk frailty models, multilevel AFT random-effect models, joint modelling of linear mixed
models and frailty models, and bivariate AFT joint survival models (\code{\link{jmfit}}).
It also provides penalized variable-selection procedures (LASSO, SCAD, and HL) for Cox frailty
models (\code{\link{frailty.vs}}) and joint AFT survival models (\code{\link{jmfit.vs}}).}
\details{
\tabular{ll}{
Package: \tab frailtyHL\cr
Type: \tab Package\cr
Version: \tab 2.4\cr
License: \tab GPL (>= 2)\cr
}
This is version 2.4 of the frailtyHL package.
}
\author{Il Do Ha, Maengseok Noh, Tuan Anh Vu, Youngjo Lee

Maintainer: Tuan Anh Vu \email{guidetuanhp@gmail.com}
}
\references{
Ha, I. D. and Lee, Y. (2003). Estimating frailty models via Poisson Hierarchical generalized linear
models. Journal of Computational and Graphical Statistics, 12, 663-681.

Ha, I. D. and Lee, Y. (2005). Comparison of hierarchical likelihood versus orthodox best linear
unbiased predictor approaches for frailty models. Biometrika, 92, 717-723.

Ha, I. D., Lee, Y. and Song, J. K. (2001). Hierarchical likelihood approach for frailty models.
Biometrika, 88, 233-243.

Ha, I. D., Jeong, J. and Lee, Y. (2017). Statistical modelling of survival data with random effects.
Springer.

Lee, Y., Nelder, J. A. and Pawitan, Y. (2017). Generalised linear models with random effects:
unified analysis via h-likelihood. 2nd Edition. Chapman and Hall: London.

Hao, L., Ha, I. D., Jeong, J. and Lee, Y. (2024). Joint AFT random-effect modeling approach for
clustered competing-risks data. Journal of Statistical Computation and Simulation, 94(10), 2114--2142.

Hao, L. and Ha, I. D. (2026). Penalized Variable Selection for Joint AFT Random-Effect Model With
Clustered Competing-Risks Data. Pharmaceutical Statistics, 25, e70084. \doi{10.1002/pst.70084}}
\examples{
data(kidney)
kidney_g12<-frailtyHL(Surv(time,status)~sex+age+(1|id),kidney)
}
