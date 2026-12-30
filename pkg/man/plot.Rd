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

\S4method{plot}{VegsoupPartition,missing}(x, ord, choices = NULL, spider = TRUE,
     ellipse = TRUE, conf = 0.68, label = TRUE, legend, col, pch, cex = 1,
     main = NULL, ...)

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
  \item{ ord }{
	ordination of the plots of \code{x}, any object understood by
	\code{\link[vegan]{scores}}, for example the result of
	\code{\link[vegan]{metaMDS}}, or a matrix with plots in rows. If missing,
	principal coordinates are computed.
  }
  \item{ choices }{
	axes shown, at least two. Defaults to the first three axes, or to two if there
	are no more.
  }
  \item{ spider }{
	logical. Connect plots to the centroid of their partition.
  }
  \item{ ellipse }{
	logical. Draw an ellipse for each partition with at least three plots.
  }
  \item{ conf }{
	expected share of the plots of a partition that are inside of its ellipse,
	assuming a normal distribution.
  }
  \item{ label }{
	logical. Label the centroids of partitions, with numbers if there is a legend,
	otherwise with \code{\link{partitionNames}}.
  }
  \item{ legend }{
	logical. Draw a legend with the number of plots in each partition, defaults to
	\code{TRUE} for more than two axes.
  }
  \item{ cex }{
	size of points.
  }
  \item{ main }{
	title of the figure.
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
	selected. For \code{VegsoupPartition} objects \code{col} gives the colours of
	partitions.
  }
  \item{ pch }{
	symbols of partitions.
  }
  \item{ \dots }{
	graphical parameters passed to \code{\link{plot}} for \code{VegsoupPartition}
	and \code{VegsoupOptimstride} objects, otherwise not used.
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
	  Partitions in ordination space. More than two axes give a matrix of plots, one
	  panel for each pair of axes, all with the same scale. Two axes give a single
	  panel that can be combined with other plots.

	  By default the ordination is a principal coordinates analysis with
	  \code{\link[vegan:dbrda]{capscale}} of \code{\link{as.dist}(x)}. These are the
	  dissimilarities set by \code{vegtrans(x)}, \code{decostand(x)} and
	  \code{vegdist(x)}, on which the classification is based. The location of
	  plots is not used, see argument \code{alpha} of \code{\link{VegsoupPartition}}. Labels of axes give the
	  explained variation, in percent of the sum of positive eigenvalues.
	  The scores preserve distances among plots.

	  Each partition has its own combination of colour and symbol, up to a number of
	  45 partitions. To save time pass the returned ordination as argument
	  \code{ord} if several plots are drawn.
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
object of class \code{"capscale"} unless \code{ord} is given. The method for class \code{VegsoupOptimstride}
invisibly returns the values plotted: a matrix for \code{mode} 1 and 2,
\code{\link{stride}(x)} for \code{mode = 3}, and a list of matrices with
thresholds in rows for \code{mode = 4}.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{hist}},
\code{\link{partitionNames}},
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
ord <- plot(x)

# only two axes, with names of partitions
partitionNames(x) <- c("first", "second", "third")
plot(x, ord = ord, choices = c(1, 3))

# another ordination
ord <- vegan::metaMDS(as.dist(x), trace = 0)
plot(x, ord = ord, ellipse = FALSE, main = "NMDS")

# number of faithful species
x <- OptimStride(windsfeld, k = 6, method = c("ward", "pam"))
plot(x)
plot(x, mode = 2, oc.threshold = 5)
plot(x, mode = 3, oc.threshold = 5)
plot(x, mode = 4)
}

\keyword{ methods }
\keyword{ hplot }
