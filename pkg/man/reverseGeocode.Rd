\encoding{UTF-8}

\name{reverseGeocode}
\alias{reverseGeocode}
\alias{reverseGeocode,Vegsoup-method}
\alias{reverseGeocode,SpatialPointsDataFrame-method}

\title{ Reverse Geocoding }

\description{
Obtains names of localities from coordinates of plots using OpenStreetMap data.
}

\usage{
\S4method{reverseGeocode}{Vegsoup}(x, ...)

\S4method{reverseGeocode}{SpatialPointsDataFrame}(x, ...)
}

\arguments{
  \item{ x }{
	\code{Vegsoup*} or \code{SpatialPointsDataFrame} object.
  }
  \item{ \dots }{
	arguments \code{route}, \code{language} and \code{server}, see
	\sQuote{Details}.
  }
}

\details{
The locality is composed of the names of country, state, county or district,
municipality and settlement. The following arguments are available:

  \describe{
	\item{\code{route}}{
	  logical. Add the name of the nearest road or path, which needs a second
	  request for each plot. Defaults to \code{FALSE}.
	}
	\item{\code{language}}{
	  character. Preferred language of names, e.g. \code{"de"}, or several
	  separated by commas. Defaults to \code{"en"}. Local names are used if there
	  is no translation.
	}
	\item{\code{server}}{
	  character. Address of a server running \emph{Nominatim}. Defaults to the
	  public server \code{"https://nominatim.openstreetmap.org"}.
	}
  }

Neither a registration nor a key is needed. The usage policy of the public
server allows one request per second, therefore the method takes about a second
for each plot. It is not intended for large data sets. Plots with the same
coordinates are requested once and results are kept until the end of the \R
session. If the server is busy call the method again, only missing results are
requested. Coordinates of plots are sent to the server.

The string of coordinates gives elevation, latitude, longitude and precision.
Elevation is obtained from the services used by \code{\link{elevation}} and
rounded to 10 m. Precision in meters is taken from the first variable found of
\code{"horizontal.precision"}, \code{"accuracy"} and \code{"precision"}.
Missing values are omitted.

Coordinates are transformed to longitude and latitude if necessary. A
\code{SpatialPointsDataFrame} without a coordinate reference system is assumed
to have such coordinates.

Package \pkg{jsonlite} needs to be installed.
}

\value{
A modified \code{Vegsoup*} object with two additional columns
\code{"coordinate.string"} and \code{"locality"}, or a matrix holding the former
variables. The locality is \code{NA}, with a warning, if there is no result or if
the server is not available.
}

\author{
Roland Kaiser
}

\note{
Data is provided by the OpenStreetMap contributors under the Open Database
License (ODbL). Name the source if you publish results.
}

\section{Warning}{
The method will overwrite existing columns named \code{"coordinate.string"} and
\code{"locality"} if already present.
}

\references{
\url{https://nominatim.org}

\url{https://operations.osmfoundation.org/policies/nominatim/}
}

\seealso{
\code{\link{coordinates}}, \code{\link{elevation}}
}
\examples{
\dontrun{
# needs an internet connection
data(barmstein)
x <- reverseGeocode(barmstein)
x$locality
x$coordinate.string

# names in German
reverseGeocode(barmstein[1:2, ], language = "de")$locality
}
}

\keyword{ spatial }
