\encoding{UTF-8}

\name{VegsoupOptimstride-class}
\Rdversion{1.1}
\docType{class}

\alias{VegsoupOptimstride-class}

\title{ VegsoupOptimstride Class }

\description{
  Class \code{"VegsoupOptimstride"} is a class directly extending class
  \code{\linkS4class{Vegsoup}} and contains the number of faithful species for a
  series of partitionings with different methods and increasing numbers of
  partitions.
}

\section{ Objects from the Class }{
  Objects can be created by the class creator function
  \code{\link{OptimStride}}.
}

\section{ Slots }{
  \describe{
	\item{\code{optimstride}:}{
	  Object of class \code{"list"} with three components.
	  \code{indicators} is a list with one element for each method, that are
	  lists itself, giving the number of faithful species in each partition for
	  all numbers of partitions.
	  \code{partitionings} is a list of matrices with the partitions of each
	  method, plots in rows and numbers of partitions in columns.
	  \code{settings} holds the function call and its arguments.
	  Use the methods below to access the slot.
	}
  }
}

\section{ Extends }{
Class \code{"\linkS4class{Vegsoup}"}, directly.
}

\section{ Methods }{
  All methods have \code{signature(x = "VegsoupOptimstride")} and are explained in
  \code{\link{OptimStride}} if not stated otherwise.
  \describe{
	\item{summary}{
	  prints a summary, see \code{\link{summary}}.
	}
	\item{plot}{
	  plots OptimClass1, OptimClass2, or faithful species, see
	  \code{\link{plot-methods}}.
	}
	\item{method}{
	  names of the computed methods.
	}
	\item{getK}{
	  the maximum number of partitions.
	}
	\item{threshold}{
	  the threshold of the Fisher test, it can be replaced with
	  \code{threshold(x) <- value}.
	}
	\item{stride}{
	  the number of faithful species in each partition.
	}
	\item{optimclass1, optimclass2}{
	  the counts that are used to select the number of partitions.
	}
	\item{peaks, which.max}{
	  local maxima and the maximum of the curve of OptimClass1.
	}
  }
}

\references{
  Tichy, L., Chytry, M., Hajek, M., Talbot, S.S., and Botta-Dukat, Z. (2010).
  Optimclass: Using species-to-cluster fidelity to determine the optimal
  partition in classification of ecological communities. Journal of Vegetation
  Science, 21(2):287-299.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{OptimStride}},
\code{\link{VegsoupPartition}},
\code{\linkS4class{VegsoupPartition}}
}

\examples{
showClass("VegsoupOptimstride")

data(windsfeld)
x <- OptimStride(windsfeld, k = 6, method = "ward")
x
optimclass1(x)
}

\keyword{classes}

