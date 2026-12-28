\encoding{UTF-8}

\name{layer}
\docType{methods}

\alias{layer}
\alias{layer,Vegsoup-method}

\alias{layernumber}
\alias{layernumber,Vegsoup-method}

\title{ Return Stratum/Layer }

\description{
Return the layer for each species observation or each column of the species matrix.
}

\usage{
\S4method{layer}{Vegsoup}(obj, ...)
\S4method{layernumber}{Vegsoup}(obj, ...)
}

\arguments{
  \item{ obj }{
	\code{Vegsoup*} object
  }
  \item{ \dots }{
	not used.
  }
}

\details{
  Method \code{layer} simply returns the layer for each observation, equivalent
  to \code{species(obj)$layer}. \code{layernumber} returns the
  layer of each column of the species matrix (\code{colnames(obj)}) as a number that
  gives the position in \code{layers(obj)}.
}

\value{
  \code{layer} returns a character vector of length \code{nrow(species(obj))} and
  \code{layernumber} a numeric vector of length \code{ncol(obj)}.
}

\author{ Roland Kaiser }

\note{
  Do not confuse with \code{\link{layers}}, that returns the unique layers of an
  object.
}

\seealso{
\code{\link{layers}}, \code{\link{splitAbbr}}, \code{\linkS4class{Vegsoup}}
}

\examples{
data(barmstein)
x <- barmstein

# check the number of occurrences per layer
table(layer(x))

# alternative
table(species(x)$layer)

# number of species in each layer
layernumber(x)
table(layers(x)[layernumber(x)])
}
\keyword{ methods }

