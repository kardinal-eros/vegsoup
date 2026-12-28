\encoding{UTF-8}

\name{reverseGeocode}
\alias{reverseGeocode}
\alias{reverseGeocode,Vegsoup-method}
\alias{reverseGeocode,SpatialPointsDataFrame-method}

\title{ Reverse Geocoding }

\description{
Performs reverse geocoding using function \code{\link[ggmap:revgeocode]{revgeocode}} of package \pkg{ggmap}.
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
not used.
}
}

\details{
The function returns a formatted string of coordinates including elevation (as returned by \code{\link[geonames:GNsrtm3]{GNsrtm3}} of package \pkg{geonames}) and a locality description based on administrative units. The SpatialPointsDataFrame method seeks variables \code{"accuracy"} or \code{"precision"} from the object.

Both services require a registration. A key of the Google Maps Platform has to be set by \code{ggmap::register_google}. For \pkg{geonames} you will need to create a user (see the documentation of the package). In the authorization step, don't forget to activate free web services!
}

\value{
A modified \code{Vegsoup*} object with two additional columns \code{"coordinate.string"} and \code{"locality"} or a matrix holding the former variables.
}

\author{
Roland Kaiser
}

\note{
Projection is assumed to be longitude/latitude (e.g. EPSG:4326). Use \code{\link{spTransform}} for reprojection if necessary.
}

\section{Warning}{
The function was written for earlier versions of package \pkg{ggmap} and does not work with current ones. Use \code{\link{elevation}} to obtain the elevation of plots.

The method will overwrite existing columns named \code{"coordinate.string"} and \code{"locality"} if already present.
}

\seealso{
\code{\link{coordinates}}, \code{\link{elevation}}
}
\examples{
\dontrun{
# needs access to the web services, see Details
data(barmstein)
x <- reverseGeocode(barmstein)
x$locality
}
}

\keyword{ spatial }

