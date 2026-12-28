\encoding{UTF-8}

\name{Coverscale-class}
\Rdversion{1.1}
\docType{class}

\alias{Coverscale-class}
\alias{coerce,list,Coverscale-method}

\title{ Coverscale Class }

\description{
Contains the definition of a cover scale (abundance scale) associated with a \code{Vegsoup*} object.
}
\section{Objects from the Class}{
  Objects can be created by calls to the function \code{\link{Coverscale}} or
  of the form \code{new("Coverscale", ...)}.

}
\section{Slots}{
  \describe{
	\item{\code{name}:}{A \code{character} object giving a descriptive name of the definition.}
	\item{\code{codes}:}{A \code{character} vector giving the level codes for ordinal scales, or \code{NULL} for continuous scales.}
	\item{\code{lims}:}{A \code{numeric} vector defining the mean percentage cover for each entry in \code{codes}, or \code{NULL} for continuous scales.}
  }
}
\section{Methods}{
  \describe{
	\item{coerce}{
	  \code{signature(from = "list", to = "Coverscale")}:
	  The \code{from} object has to be a list of length three in the order of
	  the slots. The second and third component can be \code{NULL}.
	}
	\item{is.ordinal, is.continuous, is.occurrence}{
	  \code{signature(x = "Coverscale")}:
	  test the type of the scale, see \code{\link{is.ordinal}}.
	}
  }
}
\references{
See \code{\link{Coverscale}}.
}
\author{
Roland Kaiser
}

\seealso{
\code{\link{Coverscale}},
\code{\link{coverscale}}
}
\examples{
showClass("Coverscale")

x <- Coverscale("braun.blanquet")
x
cbind(x@codes, x@lims)

# coerce from list
as(list("my scale", c("a", "b", "c"), c(1, 10, 50)), "Coverscale")
}
\keyword{classes}

