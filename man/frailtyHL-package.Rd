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
competing risk frailty models, AFT random-effect models, and joint modelling of linear mixed models and frailty models.
It also provides penalized variable-selection procedures using LASSO, SCAD and HL
(Ha et al., 2014; Rakhmawati et al., 2021).}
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

Ha, I. D., Jeong, J.-H. and Lee, Y. (2017). Statistical modelling of survival data with
random effects: h-likelihood approach. Springer.

Ha, I. D., Pan, J., Oh, S. and Lee, Y. (2014). Variable selection in general frailty models
using penalized h-likelihood. Journal of Computational and Graphical Statistics, 23, 1044-1060.

Lee, Y., Nelder, J. A. and Pawitan, Y. (2017). Generalised linear models with random effects:
unified analysis via h-likelihood. 2nd Edition. Chapman and Hall: London.

Rakhmawati, T. W., Ha, I. D., Lee, H. and Lee, Y. (2021). Penalized variable selection for
cause-specific hazard frailty models with clustered competing-risks data.
Statistics in Medicine, 40, 6541-6557.}
\examples{
data(kidney)
kidney_g12<-frailtyHL(Surv(time,status)~sex+age+(1|id),kidney)
}
