\name{rats}
\alias{rats}
\docType{data}
\title{Rats data}
\description{
Rats data set presented by Mantel et al. (1977) is based on a tumorigenesis study of 50 litters of
female rats. For each litter, one rat was selected to receive the drug and the other two rats were
placebo-treated controls. The survival time is the time to the development of tumor, measured in
weeks. Death before occurrence of tumor yields a right-censored observation; 40 rats developed a
tumor, leading to censoring of about 73 percent.
}
\usage{data("rats")}
\format{
  A data frame with 150 observations on the following 4 variables.
  \describe{
    \item{\code{litter}}{Litter number for 50 female rats}
    \item{\code{rx}}{Treatment(1=drug, 0=placebo)}
    \item{\code{time}}{Time to the development of tumor in weeks}
    \item{\code{status}}{Censoring indicator(1=uncensored, 0=censored)}
  }
}
\references{
Mantel,N., Bohidar N. R. and Ciminera, J. L. (1977). Mantel-Haenszel analyses of litter-matched
time-to-response data, with modifications for recovery of interlitter information. Cancer Research,
37, 3863-3868.

Therneau, T. M. (2026). A Package for Survival Analysis in R. R package version 3.8-13.
\url{https://CRAN.R-project.org/package=survival}.}

