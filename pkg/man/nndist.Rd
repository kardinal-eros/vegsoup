\encoding{UTF-8}

\name{nndist}
\docType{methods}

\alias{nndist}
\alias{nndist,Vegsoup-method}

\title{ Nearest Neighbor Distances }

\description{
  Identifies the nearest neighbor of each plot in the dissimilarity matrix.
}

\usage{
\S4method{nndist}{Vegsoup}(X, ...)
}

\arguments{
  \item{ X }{
	A \code{Vegsoup*} object.
  }
  \item{ \dots }{
	Not used.
  }
}

\details{
  Dissimilarities are obtained by \code{\link{as.dist}(X)}. All
  measures are possible, also those without an upper limit such as
  \code{"euclidean"}. The default is \code{"bray"}, see \code{\link{vegdist}}.

  If several plots are equally close the first one is returned.
}

\value{
  Returns a numeric vector of distances, one for each plot. The name of the
  nearest neighboring plot is given as attribute \code{"neighbour"}. See
  \sQuote{Examples}.
}
\author{ Roland Kaiser }
\seealso{
\code{\link{outlier}}, \code{\link{as.dist}}, \code{\link{vegdist}}
}
\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

vegdist(x) <- "bray"
( r <- nndist(x) )

# get nearest neighbour plot names
attr(r, "neighbour")

# plots with the most isolated position
data(windsfeld)
x <- windsfeld
decostand(x) <- "pa"
vegdist(x) <- "bray"
head(sort(structure(as.vector(nndist(x)), names = rownames(x)), decreasing = TRUE))
}
\keyword{methods}

