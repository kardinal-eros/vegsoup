\encoding{UTF-8}

\name{plot-methods}
\docType{methods}

\alias{plot-methods}

\alias{plot,Vegsoup,missing-method}
\alias{plot,VegsoupPartition,missing-method}
\alias{plot,VegsoupOptimstride,missing-method}

\title{ Plotting methods }

\description{
Methods for function \code{plot} that give an overview of the data set, show
partitions in ordination space, or display the results of
\code{\link{OptimStride}}.
}

\usage{
\S4method{plot}{Vegsoup,missing}(x, y, ...)

\S4method{plot}{VegsoupPartition,missing}(x, y, ...)

\S4method{plot}{VegsoupOptimstride,missing}(x, mode = 1, oc.threshold = 2, method,
     retain = FALSE, ...)
}

\arguments{
  \item{ x }{
	\code{Vegsoup}, \code{VegsoupPartition} or \code{VegsoupOptimstride} object.
  }
  \item{ y }{
	must be missing.
  }
  \item{ mode }{
	\code{1} for OptimClass1 or \code{2} for OptimClass2. See
	\code{\link{OptimStride}}.
  }
  \item{ oc.threshold }{
	number of faithful species a partition must have to be counted by OptimClass2.
  }
  \item{ method }{
	character. One or several of the computed methods, defaults to all. Only
	used for \code{mode = 1}.
  }
  \item{ retain }{
	currently not used.
  }
  \item{ \dots }{
	graphical parameters passed to \code{\link{plot}} for \code{VegsoupOptimstride}
	objects, otherwise not used.
  }
}

\section{Methods}{
  \describe{
	\item{\code{signature(x = "Vegsoup", y = "missing")}}{
	  Four panels: histograms of the number of species in plots and of the number
	  of occurrences of species, and the relative frequency of cover values and
	  layers among all observations.
	}
	\item{\code{signature(x = "VegsoupPartition", y = "missing")}}{
	  Matrix of plots for the first three axes of an ordination with
	  \code{\link[vegan:dbrda]{capscale}}, below and above the diagonal. The
	  ordination uses presence/absence of species and Euclidean distances and
	  disregards \code{vegdist(x)} and \code{decostand(x)}. Plots are connected to
	  the centroids of their partitions, grey ellipses give their 95 \% confidence
	  regions.
	}
	\item{\code{signature(x = "VegsoupOptimstride", y = "missing")}}{
	  The number of faithful species (OptimClass1) or the number of partitions with
	  enough faithful species (OptimClass2) against the number of partitions. For
	  OptimClass1 grey ticks at the top mark the peaks. More than three partitions
	  must have been computed.
	}
  }
}

\value{
The method for class \code{VegsoupPartition} invisibly returns the ordination, an
object of class \code{"capscale"}.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{hist}},
\code{\link{plotPCO}},
\code{\link{coldiss}},
\code{\link{rectangles}},
\code{\link{OptimStride}}
}

\examples{
data(windsfeld)

# overview of the data set
plot(windsfeld)

# partitions in ordination space
x <- VegsoupPartition(windsfeld, k = 3)
plot(x)

# number of faithful species
x <- OptimStride(windsfeld, k = 6, method = c("ward", "pam"))
plot(x)
plot(x, mode = 2, oc.threshold = 5)
}

\keyword{ methods }
\keyword{ hplot }
