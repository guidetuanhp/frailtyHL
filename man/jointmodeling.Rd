\name{jointmodeling}
\alias{jointmodeling}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Defining the Fixed and Random Models for the Mean and Dispersion Parameters in Joint Models}
\description{The jointmodeling specifies jointly both the hazard model in the frailty model and 
the mean model in the linear mixed model.}
\usage{
jointmodeling(Model = "mean", RespDist = "gaussian", Link = NULL, LinPred = "constant", 
RandDist = NULL, Offset = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{Model}{This option specifies the mean model when Model="mean" (default).}
  \item{RespDist}{This option specifies the distribution of response variables (linear mixed model: "gaussian" 
  or accelerated failure time model : "AFT" or frailty model : "FM")}
  \item{Link}{The link function for the linear predictor is
specified by the option Link. For "AFT" or "FM" (or "gaussian") in RespDist, it is specified by "log" (or "identity").}
  \item{LinPred}{The option LinPred specifies the fixed and
random terms for the linear predictor.}
  \item{RandDist}{The option RandDist specifies the
distributions of the random terms represented in the option LinPred.}
  \item{Offset}{The option Offset can be used to
specify a known component to be included in the linear predictor specified by LinPred
during fitting.}
}
\references{
Ha, I. D., Jeong, J.-H. and Lee, Y. (2017). Statistical modelling of survival data with
random effects: h-likelihood approach. Springer.

Hao, L., Ha, I. D., Jeong, J.-H. and Lee, Y. (2024). Joint AFT random-effect modeling
approach for clustered competing-risks data. Journal of Statistical Computation and
Simulation, 94, 2114-2142.
}
\examples{
#### 1) Cause-specific frailty models (Shared)
data(bladder,package="frailtyHL")
bl<-subset(bladder,surtime>0)
jm1<-jointmodeling(Model="mean",RespDist="FM",Link="log",
LinPred=Surv(surtime,status==1)~CHEMO+AGE+(1|center),RandDist="gaussian")
jm2<-jointmodeling(Model="mean",RespDist="FM",Link="log",
LinPred=Surv(surtime,status==2)~CHEMO+AGE+(1|center),RandDist="gaussian")
res<-jmfit(jm1,bl,jm2=jm2,data2=bl,Maxiter=200)

#### 2) Cause-specific AFT random-effect models (Shared)
jm1_aft<-jointmodeling(Model="mean",RespDist="AFT",Link="log",
LinPred=Surv(surtime,status==1)~CHEMO+AGE+SEX+factor(PRIORREC)+
factor(NOTUM)+TUM3CM+TLOCC+CIS+factor(GLOCAL)+(1|center),RandDist="gaussian")
jm2_aft<-jointmodeling(Model="mean",RespDist="AFT",Link="log",
LinPred=Surv(surtime,status==2)~CHEMO+AGE+SEX+factor(PRIORREC)+
factor(NOTUM)+TUM3CM+TLOCC+CIS+factor(GLOCAL)+(1|center),RandDist="gaussian")
fit_aft<-jmfit(jm1_aft,bl,jm2=jm2_aft,data2=bl)
}
