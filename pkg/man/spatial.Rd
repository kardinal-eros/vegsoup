\encoding{UTF-8}

\name{spatial}
\docType{methods}

\alias{coordinates}
\alias{coordinates,Vegsoup-method}
\alias{coordinates,Sites-method}

\alias{coordinates<-}
\alias{coordinates<-,Vegsoup-method}
\alias{coordinates<-,Vegsoup,ANY-method}

\alias{bbox}
\alias{bbox,Vegsoup-method}

\alias{ext}
\alias{ext,Vegsoup-method}

\alias{proj4string}
\alias{proj4string,Vegsoup-method}

\alias{proj4string<-}
\alias{proj4string<-,Vegsoup-method}
\alias{proj4string<-,Vegsoup,ANY-method}

\alias{spTransform}
\alias{spTransform,Vegsoup-method}
\alias{spTransform,Vegsoup,ANY-method}

\alias{CRS}

\alias{project}
\alias{project,Vegsoup-method}

\alias{SpatialPointsVegsoup}
\alias{SpatialPointsVegsoup,Vegsoup-method}

\alias{SpatialPolygonsVegsoup}

\alias{as.sf}
\alias{as.sf,Vegsoup-method}

\alias{over}
\alias{over,Vegsoup-method}
\alias{over,Vegsoup,SpatialPolygonsDataFrame-method}
\alias{over,Vegsoup,SpatVector-method}
\alias{over,Vegsoup,sf-method}

\alias{vect}
\alias{vect,Vegsoup-method}

\title{ Spatial Methods for \code{Vegsoup*} Objects } 

\description{
Spatial methods for the locations of plots. These are stored as the geometry of
slot \code{sites}, which is an object of class \code{"sf"} (package \pkg{sf}).
}

\usage{
\S4method{coordinates}{Vegsoup}(obj)

\S4method{coordinates}{Sites}(obj)

\S4method{as.sf}{Vegsoup}(x, ...)

\S4method{coordinates}{Vegsoup}(obj) <- value

\S4method{bbox}{Vegsoup}(obj)

\S4method{ext}{Vegsoup}(x)

\S4method{proj4string}{Vegsoup}(obj)

\S4method{proj4string}{Vegsoup}(obj) <- value

\S4method{spTransform}{Vegsoup}(x, CRSobj, ...)

\S4method{project}{Vegsoup}(x, y, partial = FALSE, ...)

\S4method{SpatialPointsVegsoup}{Vegsoup}(obj)

SpatialPolygonsVegsoup(obj)

\S4method{vect}{Vegsoup}(x, ...)

\S4method{over}{Vegsoup}(x, y, returnList = FALSE, fn = NULL, ...)
}

\arguments{
  \item{ x, obj }{
	\verb{Vegsoup} object.
  }
  \item{ y }{
	For \code{over} polygons of class \code{"sf"}, \code{SpatVector} or
	\code{SpatialPolygonsDataFrame}. For \code{project} the same as \code{CRSobj},
	or a \code{SpatRaster} or \code{SpatVector} object to take the coordinate
	reference system from.
  }

  \item{ value }{
	For \code{coordinates} a formula that gives two or three numeric variables of
	\code{sites(obj)}, e.g. \code{~X+Y}. These variables are removed from sites
	and the coordinate reference system is unset.

	For \code{proj4string} the same as \code{CRSobj}.
  }
  \item{ CRSobj }{
	A coordinate reference system: a character such as \code{"EPSG:4326"}, a
	numeric EPSG code, or an object of class \code{"crs"} (see
	\code{\link[sf]{st_crs}}) or \code{"CRS"} (see \code{\link[sp]{CRS}}).
	Function \code{CRS} is re-exported from package \pkg{sp}.
  }
  \item{ \dots }{
	Not used.
  }
  \item{ returnList, fn }{
	Not used.
  }
  \item{ partial }{
  Not used.
  }
}

\details{
The geometry always is in the same order as sites data and species. Function
\code{\link{sites}} returns sites data without geometry.

\itemize{
  \item
  \code{coordinates} retrieves or sets the spatial coordinates. Note, in
  contrast to the generic method defined in package \pkg{sp} it is possible
  to set coordinates, where they have already been set (accounts for class
  Vegsoup only)! The coordinates method for class \code{\linkS4class{Sites}}
  tries to get coordinates from named variables longitude and latitude,
  otherwise coordinates are missing (\code{NA}).
  A warning is raised if coordinates are present, but incomplete or invalid,
  the plots concerned have missing coordinates.
  The geometry of plots without coordinates is an empty point. Such plots are
  omitted from maps and by \code{bbox}. Methods \code{over} and \code{extract} return
  \code{NA} for them, and \code{SpatialPointsVegsoup} raises an error.
  Columns of the matrix are named x and y (and z).
  Western longitudes and southern latitudes are either given with a minus sign
  or with the letters W and S.

  \item
  \code{as.sf} returns sites data and geometry as an object of class \code{"sf"}.
  Column \code{plot} is added in front, because row names get lost in many file
  formats. The same is achieved with \code{as(x, "sf")}.

  \item
  \code{bbox} retrieves the spatial extent (extremes) from \code{coordinates(obj)}.

  \item
  \code{ext} returns the same but as class \code{\link[terra:SpatExtent-class]{SpatExtent}}.

  \item
  \code{proj4string} retrieves or sets the projection attributes (coordinate
  reference system) as a \emph{PROJ} string. The replacement method does not
  transform coordinates.

  \item
  \code{spTransform} provides transformation between datum(s) and conversion between
  projections (also known as projection and/or re-projection).

  \item \code{project} does the same as \code{spTransform}.
  
  \item
  \code{vect} returns the coordinates as SpatVector, \code{SpatialPointsVegsoup}
  as \code{SpatialPointsDataFrame} (package \pkg{sp}).

  \item
  \code{over} adds the attributes of polygons to sites. The first polygon is
  taken if there are more at the location of a plot.

  \item
  \code{SpatialPolygonsVegsoup} is defunct. Objects do not store polygons of
  plots since version 0.3-0.
}
}

\value{
An object depending on the input class.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{sites}}, \code{\link{updateVegsoup}}, \code{\link{extract}}, \code{\link[terra]{vect}},
\code{\link[terra]{project}}, \code{\link[terra]{extract}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# coordinate reference system of data set is WGS 84
proj4string(x)

# transform to WGS 84 / Pseudo Mercator
xt <- spTransform(x, "EPSG:3857")
coordinates(xt)

# plain matrix of coordinates
coordinates(x)

# sites data with geometry as class 'sf'
as.sf(x)

# bounding box
bbox(x)

# extent, the same as above but returned as class 'SpatExtent'
# as defined in package 'terra'
ext(x)

# add attributes of polygons to the sites data
p <- sf::st_buffer(sf::st_centroid(sf::st_union(as.sf(xt))), 1000)
p <- sf::st_sf(region = "Barmsteine", geometry = p)
over(xt, p)$region

# assign new coordinates
# first create the data as columns
x$X <- rnorm(nrow(x))
x$Y <- rnorm(nrow(x))
sites(x)

# use the formula interface
coordinates(x) <- ~X+Y
coordinates(x)

# the same as class 'SpatialPointsDataFrame' (package 'sp')
class(SpatialPointsVegsoup(x))
}
\keyword{ methods }

