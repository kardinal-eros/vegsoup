\encoding{UTF-8}

\name{quicklook}
\docType{methods}

\alias{quicklook}
\alias{quicklook,Vegsoup-method}
\alias{quicklook,VegsoupPartition-method}

\title{ Draw Map of Plot Locations }

\description{
Opens an interactive map of plot locations in the browser window or in the
viewer of \sQuote{RStudio}, on top of a topographic map or an aerial image.
}

\usage{
\S4method{quicklook}{Vegsoup}(x, provider = c("OpenTopoMap", "Esri.WorldImagery"), ...)

\S4method{quicklook}{VegsoupPartition}(x, provider = c("OpenTopoMap", "Esri.WorldImagery"), ...)
}

\arguments{
  \item{ x }{
	\code{Vegsoup*} object.
  }
  \item{ provider }{
	character. Background maps, one or several names in the list
	\code{\link[leaflet]{providers}} of package \pkg{leaflet}. The first is
	shown when the map opens, a control allows to switch between them.
  }
  \item{ \dots }{
	\code{radius}, the size of points in pixels (default 6), and arguments
	passed on to \code{\link[leaflet:map-layers]{addCircleMarkers}}, for
	example \code{clusterOptions}.
  }
}

\details{
The method uses package \pkg{leaflet}, which needs to be installed. A
registration or an API key is not needed for the default maps, but an internet
connection is. The name of a plot is shown if the mouse is moved over a point.
Points of \code{VegsoupPartition} objects are colored according to partitions.

Coordinates are transformed to longitude and latitude. If the coordinate
reference system is missing they are assumed to be longitude and latitude, and
it is an error if they are out of range.

Useful maps for Austria are \code{"BasemapAT.basemap"} and
\code{"BasemapAT.orthofoto"}. The standard map of \sQuote{OpenStreetMap}
(\code{"OpenStreetMap"}) might not be displayed, because its server
refuses requests from local files.

The map can be saved with function \code{saveWidget} of package
\pkg{htmlwidgets}. The first example shows how to plot locations without a web
service.
}

\value{
Invisibly returns the map, an object of class \code{leaflet}. Further layers can
be added with the functions of package \pkg{leaflet}. A browser window is only
opened in interactive sessions.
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

# maps for Austria
quicklook(x, provider = c("BasemapAT.basemap", "BasemapAT.orthofoto"))

# save the map
m <- quicklook(x)
htmlwidgets::saveWidget(m, "map.html")
}
}

\keyword{ methods }
\keyword{ hplot }
