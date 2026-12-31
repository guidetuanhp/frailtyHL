\name{frailty.vs}
\alias{frailty.vs}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Penalized Variable Selection for Frailty Models}
\description{\code{frailty.vs} implements penalized variable-selection procedures
(LASSO, SCAD and HL) for fixed effects in frailty models.}
\usage{
frailty.vs(formula, model, penalty, data, B = NULL, v = NULL, 
alpha = NULL, tun1 = NULL, tun2 = NULL, varfixed = FALSE, varinit = 0.1)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{A formula object, with the response on the left of a ~ operator, and the terms for
the fixed and random effects on the right. e.g. formula=Surv(time,status)~x+(1|id),
time : survival time, status : censoring indicator having 1 (0) for uncensored
(censored) observation, x : fixed covariate, id : random effect.}
  \item{model}{Log-normal frailty models ("lognorm")}
  \item{penalty}{Penalty functions ("LASSO" or "SCAD" or "HL")}
  \item{data}{Dataframe used}
  \item{B}{Initial values of fixed effects}
  \item{v}{Initial values of random effects. Zeros are default}
  \item{alpha}{Initial value of variance of random effects.}
  \item{tun1}{Tuning parameter gamma for LASSO, SCAD and HL}
  \item{tun2}{Tuning parameter omega for HL}
  \item{varfixed}{Logical value: if TRUE (FALSE), the value of one or more of the variance terms for the frailties is fixed (estimated).}
  \item{varinit}{Starting values for frailties, the default is 0.1.} 
}
\references{
Ha, I. D., Pan, J., Oh, S. and Lee, Y. (2014). Variable selection in general frailty models
using penalized h-likelihood. Journal of Computational and Graphical Statistics, 23, 1044-1060.

Rakhmawati, T. W., Ha, I. D., Lee, H. and Lee, Y. (2021). Penalized variable selection for
cause-specific hazard frailty models with clustered competing-risks data.
Statistics in Medicine, 40, 6541-6557.
}
