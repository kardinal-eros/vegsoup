\encoding{UTF-8}

\name{extract}
\docType{methods}

\alias{extract}
\alias{extract,SpatRaster,Vegsoup-method}

\title{ Extract Values from Raster Objects }

\description{
  Extract the values of the cells of a \code{"SpatRaster"} object for the
  locations of a \verb{Vegsoup} object; that is perform
  a spatial query.
}

\usage{
\S4method{extract}{SpatRaster,Vegsoup}(x, y, ...)
}

\arguments{
  \item{ x }{
	A \code{SpatRaster} object.
  }
  \item{ y }{
	A \code{Vegsoup*} object.
  }
  \item{ \dots }{
	Additional arguments passed to \code{\link[terra:extract]{extract}}.
  }
}

\details{
  See the documentation of \code{\link[terra:extract]{extract}} in
  \pkg{terra} for details and additional arguments.
}

\value{
  See \code{\link[terra:extract]{extract}} in \pkg{terra}. By default a
  \code{data.frame} with a row for each plot (in the order of
  \code{rownames(y)}) and a column for each layer of the raster.
}

\note{
  Both objects need the same coordinate reference system, see
  \code{\link{spTransform}}.
}

\seealso{
\code{\link{over}} for polygons, \code{\link{coordinates}}
}

\author{ Roland Kaiser }

\examples{
require(terra)

# SpatRaster
r1 <- rast(ncols = 10, nrows = 10, xmin = 0, xmax = 1, ymin = 0, ymax = 1)
r1[] <- sample(1:ncell(r1))

x <- coenoflex()

plot(r1)
points(x)

extract(r1, x)

# SpatRaster with 2 layers
r2 <- rast(ncol = 10, nrow = 10, xmin = 0, xmax = 1, ymin = 0, ymax = 1)
r2[] <- sample(1:ncell(r2))

s <- c(r1, r2)
extract(s, x)
}

\keyword{methods}
\keyword{spatial}

