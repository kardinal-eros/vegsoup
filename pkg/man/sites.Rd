\encoding{UTF-8}

\name{sites Vegsoup}
\docType{methods}

\alias{sites}
\alias{sites,Vegsoup-method}

\alias{sites<-}
\alias{sites<-,Vegsoup-method}
\alias{sites<-,Vegsoup,data.frame-method}
\alias{sites<-,Vegsoup,sf-method}

\title{ Methods for the Sites Slot of \code{Vegsoup*} Objects }

\description{
Accessor and replacement methods acting on \emph{slot 'sites'}.
}
\usage{
\S4method{sites}{Vegsoup}(obj)
\S4method{sites}{Vegsoup}(obj) <- value
}

\arguments{
  \item{ obj }{
	A \code{Vegsoup*} object.
  }
  \item{ value }{
	An object of class \code{"data.frame"} or \code{"sf"}.
  }
}
\details{
  The value object in the replacement function needs to have rownames matching
  \code{rownames(obj)}. The order is respected and leads to reordering of the
  object to which the value object is assigned.

  Slot \code{sites} is of class \code{"sf"} (package \pkg{sf}) and also holds the
  locations of plots. \code{sites(obj)} drops the geometry, use
  \code{\link{as.sf}} to keep it. The geometry remains unchanged if a
  \code{"data.frame"} is assigned and is replaced if value is of class
  \code{"sf"}, which must have a point for each plot.
}
\value{
  For \code{sites(obj)} a data.frame,
  and for the replacement method an object depending on the input class.
}
\author{ Roland Kaiser }
\seealso{
\code{\linkS4class{Vegsoup}}, \code{\linkS4class{Sites}},
\code{\link{as.sf}}, \code{\link{coordinates}}, \code{\link{names}}
}
\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

sites(x)

# keep only some variables
sites(x) <- sites(x)[, c("elevation", "slope", "expo", "cov", "hcov")]
summary(sites(x))

# add variables from another source by plot names
y <- data.frame(pH = c(7.1, 7.4, 7.2), row.names = c("bs02", "bs01", "bs06"))
x$pH <- y[rownames(x), "pH"]
sites(x)

# use replacement to shuffle the order of plots
sites(x) <- sites(x)[sample(rownames(x)), ]
rownames(x)
}
\keyword{ methods }

