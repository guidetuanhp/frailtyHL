\name{jmfit}
\alias{jmfit}
\alias{print.jmfit}
\alias{summary.jmfit}
\alias{print.summary.jmfit}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Joint Modelling of Longitudinal and Time-to-Event Data}
\description{
jmfit is used to fit joint modelling of longitudinal and time-to-event 
data by using h-likelihood. The response of interest would involve repeated measurements
over time on the same subject as well as time to an event of interest
with or without competing risks.
}
\usage{
jmfit(jm1, data, jm2 = NULL, data2 = NULL, Maxiter = 200)

\method{print}{jmfit}(x, digits = 5, ...)

\method{summary}{jmfit}(object, ...)

\method{print}{summary.jmfit}(x, digits = 5, ...)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{jm1}{list of \code{jointmodeling} objects which specify the first reponses of interest.}
  \item{data}{list of dataframes containing the variables used in the jm1.}
  \item{jm2}{list of \code{jointmodeling} object which specifies the second reponses.}
  \item{data2}{dataframes containing the variables used in the jm2.}
  \item{Maxiter}{numeric, maximum number of iterations}
  \item{x}{a fitted object of class \code{"jmfit"} or \code{"summary.jmfit"}.}
  \item{object}{a fitted object of class \code{"jmfit"}.}
  \item{digits}{numeric, number of digits for printing; default=5.}
  \item{...}{further arguments passed to or from other methods.}
}

