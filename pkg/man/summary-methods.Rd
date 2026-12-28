\encoding{UTF-8}

\name{summary-methods}
\docType{methods}

\alias{summary}
\alias{summary-methods}
\alias{summary,Vegsoup-method}
\alias{summary,VegsoupPartition-method}
\alias{summary,VegsoupPartitionFidelity-method}
\alias{summary,VegsoupOptimstride-method}

\title{ Summary of Object }

\description{
  Summary methods for \code{Vegsoup*} objects.
}

\usage{
\S4method{summary}{Vegsoup}(object, choice = c("all", "species", "sites"), ...)

\S4method{summary}{VegsoupPartition}(object, choice = c("all", "species", "sites",
        "partition"), ...)

\S4method{summary}{VegsoupPartitionFidelity}(object, choice = c("all", "species",
        "sites", "partition", "fidelity"), ...)

\S4method{summary}{VegsoupOptimstride}(object, oc.threshold = 2)
}

\arguments{
  \item{ object }{
	an object of one of the classes given in \sQuote{Usage}.
  }
  \item{ choice }{
	character. The part of the summary to print, can be abbreviated. Defaults to
	\code{"all"}.
  }
  \item{ oc.threshold }{
	numeric. The threshold of OptimClass 2, see \code{\link{optimclass2}}.
  }
  \item{ \dots }{
	not used.
  }
}

\value{
  The methods are called for their side effect, printing on the console. The
  method for class \code{VegsoupOptimstride} invisibly returns a list of the
  statistics printed.
}

\section{Methods}{
  \describe{
	\item{\code{signature(object = "Vegsoup")}}{
	  Number of species and plots, matrix fill, layers, cover scale,
	  standardization and dissimilarity set for the object, sites variables, and
	  spatial extent. If the object has only one plot a species list is printed.
	}
	\item{\code{signature(object = "VegsoupPartition")}}{
	  Also prints the number of plots in each partition and the partitioning method.
	}
	\item{\code{signature(object = "VegsoupPartitionFidelity")}}{
	  Also prints the fidelity measure.
	}
	\item{\code{signature(object = "VegsoupOptimstride")}}{
	  Prints results Optimclass 1 and 2, position of peaks, and maxima.
	}
  }
}

\author{ Roland Kaiser }

\examples{
require(vegsoup)

data(windsfeld)
x <- windsfeld

summary(x)

# a single plot
summary(x[1, ])

y <- VegsoupPartition(x, k = 2)
summary(y)
summary(y, "partition")

summary(fidelity(y, verbose = FALSE), "fidelity")

summary(OptimStride(x, k = 4, method = c("flexible", "pam")))
}

\keyword{ methods }

