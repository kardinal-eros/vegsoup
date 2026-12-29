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
     retain = FALSE, ft.threshold, col, lty, ...)
}

\arguments{
  \item{ x }{
	\code{Vegsoup}, \code{VegsoupPartition} or \code{VegsoupOptimstride} object.
  }
  \item{ y }{
	must be missing.
  }
  \item{ mode }{
	\code{1} for OptimClass1, \code{2} for OptimClass2, \code{3} for the number of
	faithful species in each partition, or \code{4} for OptimClass1 with several
	thresholds. See \sQuote{Methods} and \code{\link{OptimStride}}.
  }
  \item{ oc.threshold }{
	number of faithful species a partition must have to be counted by OptimClass2.
  }
  \item{ method }{
	character. One or several of the computed methods, defaults to all.
  }
  \item{ retain }{
	currently not used.
  }
  \item{ ft.threshold }{
	threshold of the Fisher test, defaults to that of the object. For
	\code{mode = 4} a vector of thresholds, defaults to \code{10^-(2:6)}.
  }
  \item{ col, lty }{
	colours and line types of the selected methods for \code{mode = 1} and
	\code{mode = 2}. By default a method keeps its colour if only some methods are
	selected.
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
	  ordination uses presence/absence of species and the measure set by
	  \code{vegdist(x)}, it disregards \code{decostand(x)}. Plots are connected to
	  the centroids of their partitions, grey ellipses give their 95 \% confidence
	  regions.
	}
	\item{\code{signature(x = "VegsoupOptimstride", y = "missing")}}{
	  The number of faithful species (OptimClass1) or the number of partitions with
	  enough faithful species (OptimClass2) against the number of partitions. For
	  OptimClass1 dots mark the maximum of each method, and grey ticks at the top
	  the peaks. For OptimClass2 the grey line gives the highest possible value.

	  \code{mode = 3} draws a panel for each method. Each column is a number of
	  partitions and has a cell for each partition, sorted by the number of
	  faithful species. White cells are partitions without any faithful species.
	  Partitions below the black line have at least \code{oc.threshold} faithful
	  species, their number is OptimClass2.

	  \code{mode = 4} draws a panel for each method with OptimClass1 for several
	  thresholds, as fraction of the maximum of each curve. The number of
	  partitions is well supported if maxima do not depend on the threshold.
	}
  }
}

\value{
The method for class \code{VegsoupPartition} invisibly returns the ordination, an
object of class \code{"capscale"}. The method for class \code{VegsoupOptimstride}
invisibly returns the values plotted: a matrix for \code{mode} 1 and 2,
\code{\link{stride}(x)} for \code{mode = 3}, and a list of matrices with
thresholds in rows for \code{mode = 4}.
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
plot(x, mode = 3, oc.threshold = 5)
plot(x, mode = 4)
}

\keyword{ methods }
\keyword{ hplot }
