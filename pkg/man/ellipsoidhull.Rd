\encoding{UTF-8}

\name{ellipsoidhull}
\docType{methods}

\alias{ellipsoidhull}
\alias{ellipsoidhull,VegsoupPartition-method}

\title{ Add Ellipsoid Hulls of Partitions to a Map }

\description{
Computes the ellipsoid hull, the smallest ellipse that contains all plots, for
the coordinates of each partition and adds it to the current plot.
}

\usage{
\S4method{ellipsoidhull}{VegsoupPartition}(x, tol = 0.01, maxit = 5000, ret.wt = FALSE,
	ret.sqdist = FALSE, ret.pr = FALSE)
}

\arguments{
  \item{ x }{
	\code{VegsoupPartition} object.
  }
  \item{ tol, maxit, ret.wt, ret.sqdist, ret.pr }{
	passed to \code{\link[cluster]{ellipsoidhull}} in package \pkg{cluster}.
  }
}

\details{
A plot must have been drawn before, in the coordinates of \code{x}. Plots are
added as points. At least three plots are needed for a hull, the plots of smaller
partitions are marked with larger points instead.

For all other objects the function in package \pkg{cluster} is called.
}

\value{
Invisibly returns a list with an element for each partition, an object of class
\code{"ellipsoid"}, or the coordinates if there are less than three plots.
}

\author{ Roland Kaiser }

\seealso{
  \code{\link[cluster]{ellipsoidhull}} in package \pkg{cluster},
  \code{\link{coordinates}}, \code{\link{quicklook}}, \code{\link{KML}}
}

\examples{
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 3)

plot(coordinates(x)[, 1:2], asp = 1.5)
h <- ellipsoidhull(x)

# area of hulls, in squared degrees
sapply(h, cluster::volume)
}

\keyword{ methods }
\keyword{ hplot }
