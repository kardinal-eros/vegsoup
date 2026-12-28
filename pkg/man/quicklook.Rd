\encoding{UTF-8}

\name{quicklook}
\docType{methods}

\alias{quicklook}
\alias{quicklook,Vegsoup-method}

\title{ Draw Map of Plot Locations }

\description{
Opens a browser window and plots pushpins of plot coordinates on top of
\sQuote{Google Maps}.
}

\usage{
\S4method{quicklook}{Vegsoup}(x)
}

\arguments{
  \item{ x }{
	\code{Vegsoup*} object.
  }
}

\details{
The method uses function \code{\link[googleVis]{gvisMap}} of package
\pkg{googleVis}, which needs to be installed. It creates a web page and opens it
in the default browser. The pushpins
are labeled with the names of plots. Coordinates must be given as longitude and
latitude, see \code{\link{spTransform}} if they are not.

The first example shows how to plot locations without a web service.
}

\value{
Invisibly returns the object created by \code{\link[googleVis]{gvisMap}}.
}

\author{ Roland Kaiser }

\seealso{
  \code{\link{KML}}, \code{\link{coordinates}}, \code{\link{as.sf}}
}

\examples{
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 3)

# a plain map with colors according to partitions
plot(sf::st_geometry(as.sf(x)), col = partitioning(x), pch = 16, axes = TRUE)

\dontrun{
quicklook(x)
}
}

\keyword{ methods }
\keyword{ hplot }
