\encoding{UTF-8}

\name{elevation}

\docType{methods}

\alias{elevation}
\alias{elevation,Vegsoup-method}

\title{ Query Elevation }

\description{
Get the elevation of plots from web services and assign it to the sites data.
}

\usage{
\S4method{elevation}{Vegsoup}(obj, source = c("auto", "austria", "opentopodata"),
	dataset = "eudem25m,mapzen", ...)
}

\arguments{
  \item{ obj }{
	an object inheriting from class \code{Vegsoup}.
  }
  \item{ source }{
	character. Web service to use. The default \code{"auto"} queries
	\code{"austria"} first, and \code{"opentopodata"} for all plots without
	a result.
  }
  \item{ dataset }{
	character. Name of a data set of Open Topo Data. If there is more than one,
	separated by commas, the first with a value is used for each plot.
  }
  \item{ \dots }{
	not used.
  }
}

\details{
\code{source = "austria"} is the Austrian Elevation Service by Manfred Egger. It gives the
elevation from a digital terrain model with a resolution of 10 m that covers Austria. The
data are licensed under CC BY 3.0 AT. If you use the results give credit to geoland.at and
to \sQuote{Copyright (c) 2017, Manfred Egger}.

\code{source = "opentopodata"} is the public server of Open Topo Data. By default the data set
EU-DEM with a resolution of 25 m is used for Europe, and Mapzen with a resolution of about 30 m for
the rest of the world. The latter also has depths of the sea, hence values can be negative.
See \url{https://www.opentopodata.org} for other data sets and their licenses. The server accepts
1000 requests per day with up to 100 plots each. Package \pkg{jsonlite} is needed.

Coordinates of plots are sent to these services. They are transformed if necessary.
}

\value{
An object of the same class as \code{obj} with an additional column \code{"elevation"} in the
sites data, meters rounded to one decimal place. If there is already a column of this name it is
retained, and the result is named \code{"elevation.dem"}. Plots without a result are \code{NA} and
a warning is raised.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{extract}} to get values from a raster file.
}

\note{
The Austrian service needs a request for almost every plot, this may take a while for large objects.
}

\examples{
require(vegsoup)

data(berchtesgaden)
x <- berchtesgaden

# needs an internet connection
\dontrun{
x <- elevation(x)
x$elevation
}
}
\keyword{ methods }
\keyword{ spatial }
