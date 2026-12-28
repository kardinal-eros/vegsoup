\encoding{UTF-8}

\name{KML}
\docType{methods}

\alias{KML}
\alias{KML,Vegsoup-method}
\alias{KML,VegsoupPartition-method}

\title{ Write KML Files to Disk }

\description{
  Writes the locations of plots to a file that can be displayed in Google Earth.
}

\usage{
\S4method{KML}{Vegsoup}(x, filename, add.label, thumbnail.url.path, website.url.path, ...)

\S4method{KML}{VegsoupPartition}(x, filename, add.label, thumbnail.url.path, website.url.path, ...)
}

\arguments{
  \item{ x }{
   \code{'Vegsoup'} or \code{'VegsoupPartition'} object.
   }
  \item{ filename }{
	path to a file. If missing \file{plots.kml}, respectively
	\file{partitions.kml}, is written to the working directory.
  }
  \item{ add.label }{
	logical. Label pushpins with the names of plots. Only used for objects of class
	\code{"VegsoupPartition"}, where it defaults to \code{FALSE}. Otherwise labels
	are always present.
  }
  \item{ thumbnail.url.path }{
	A URL that serves a key photograph of the plot, the name of the plot is
	appended. Only used for objects of class \code{"VegsoupPartition"}, otherwise
	the default server applies.
  }
  \item{ website.url.path }{
	As above, but a URL that serves a photo gallery of the plot.
  }
  \item{ \dots }{
	Not used at the moment.
  }
}

\details{
  The method defined for \verb{Vegsoup} creates pushpins that when clicked
  show a bubble with the species list of the plot and, if available, a key
  photograph that is linked to a photo gallery.

  For \code{"VegsoupPartition"} objects a KML file structured in folders is
  created. Each folder contains all plots of a partition. The pushpins show the
  number of the partition, or a letter if there are more than 10 partitions. No
  more than 25 partitions are possible.

  Coordinates must be given as longitude and latitude, see
  \code{\link{spTransform}} if they are not.
}
\value{
  Invisibly returns the lines written to the file.
}
\author{ Roland Kaiser }

\seealso{
\code{\link{quicklook}}, \code{\link{coordinates}}
}
\examples{
require(vegsoup)

data(barmstein)

f <- tempfile(fileext = ".kml")
KML(barmstein, filename = f)

# the same file can be read with package sf
if ("KML" \%in\% sf::st_drivers()$name) sf::st_read(f)

# one folder for each partition
x <- VegsoupPartition(barmstein, k = 2)
KML(x, filename = f, add.label = TRUE)
}
\keyword{ methods }

