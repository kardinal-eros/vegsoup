\encoding{UTF-8}

\docType{methods}

\name{OptimStride}
\alias{OptimStride}

\alias{method}
\alias{method,VegsoupOptimstride-method}

\alias{stride}
\alias{stride,VegsoupOptimstride-method}

\alias{threshold}
\alias{threshold,VegsoupOptimstride-method}
\alias{threshold<-}
\alias{threshold<-,VegsoupOptimstride,numeric-method}

\alias{optimclass1}
\alias{optimclass1,VegsoupOptimstride-method}

\alias{optimclass2}
\alias{optimclass2,VegsoupOptimstride-method}

\alias{getK,VegsoupOptimstride-method}

\alias{peaks}
\alias{peaks,VegsoupOptimstride-method}

\alias{which.max}
\alias{which.max,VegsoupOptimstride-method}

\title{ Compute a Series of Partitions/Clusterings }

\description{
  Compute a series of clusterings (strides) by different methods and quantify
  their quality by the number of faithful species, those with a significant
  Fisher test. This is a means to select a clustering method and the number of
  partitions.
}

\usage{
OptimStride(x, k, ft.threshold = 1e-3, alternative = "greater",
            method = c("ward", "flexible", "pam", "kmeans", "wards",
                       "fanny", "FCM", "KM", "optpart"), fast = FALSE,
            verbose = interactive(), ...)

\S4method{method}{VegsoupOptimstride}(x, ...)

\S4method{stride}{VegsoupOptimstride}(x, method, ...)

\S4method{threshold}{VegsoupOptimstride}(x, ...)

\S4method{threshold}{VegsoupOptimstride,numeric}(x) <- value

\S4method{optimclass1}{VegsoupOptimstride}(x, ft.threshold = NULL, ...)

\S4method{optimclass2}{VegsoupOptimstride}(x, threshold = 2, ft.threshold = NULL, ...)

\S4method{getK}{VegsoupOptimstride}(x)

\S4method{peaks}{VegsoupOptimstride}(x, ...)

\S4method{which.max}{VegsoupOptimstride}(x)
}

\arguments{
  \item{ x }{
	for \code{OptimStride} a \code{Vegsoup*} object, otherwise a
	\code{VegsoupOptimstride} object.
  }
  \item{ k }{
	maximum number of partitions, all from 2 to \code{k} are computed.
  }
  \item{ ft.threshold }{
	threshold value of the Fisher test, a species is faithful to a partition if
	its p-value is lower. The default \verb{1e-03} is not very strict, Tichy et
	al. (2010) recommend to try several values. It can be changed afterwards.
	For \code{optimclass1} and \code{optimclass2} another threshold to be used
	instead of that of the object.
  }
  \item{ alternative }{
	alternative indicates the alternative hypothesis of the Fisher exact test
	and must be one of \code{"two.sided"}, \code{"greater"} or \code{"less"} (see
	\code{\link{FisherTest}} and \code{\link{fisher.test}}).
  }
  \item{ threshold }{
	number of faithful species a partition must have to be counted by
	OptimClass2. See \sQuote{Details}.
  }
  \item{ method }{
	for \code{OptimStride} one or several methods supported by
	\code{\link{VegsoupPartition}}, a function, or a list of methods and named
	functions, e.g. \code{list("ward", average = f)}. If it is missing, all listed
	methods are computed. Select some of them to save time, \code{"optpart"} is
	the slowest one. Method \code{"twinspan"} is only computed on request. For
	\code{stride} one or several of the computed methods.
  }
  \item{ fast }{
	accelerate computations using package \pkg{parallel}. Depending on the dimension of the community matrix
	and the value of \code{k}, computations may consume a serious amount of time.
	It has no effect on Windows.
  }
  \item{ verbose }{
	logical. Show a progress bar for each method.
  }
  \item{ value }{
	numeric. The new threshold of the Fisher test.
  }
  \item{ \dots }{
	additional arguments passed to \code{VegsoupPartition}, otherwise not used.
	Arguments that start with \code{mc.} are passed to \code{\link{mclapply}},
	e.g. \code{mc.cores}.
  }
}
\details{
  The implementation follows the method of Tichy et al. (2010) and uses a
  Fisher test (\code{\link{FisherTest}}) to identify the number of
  \sQuote{faithful} species. The sensitivity of this statistic is controlled by
  a threshold value (argument \code{ft.threshold}).

  OptimClass1 is the total number of faithful species summed over all
  partitions. A species counts repeatedly if it is faithful to several
  partitions. The value usually increases with the number of partitions, reaches
  a maximum and decreases again. OptimClass2 is the number of partitions with at
  least \code{threshold} faithful species. Ideally, it is equal to the number of
  partitions.

  The dissimilarity measure and standardization are taken from the input object
  (see \code{\link{vegdist}} and \code{\link{decostand}}).

  All partitions are kept. Therefore another threshold does not need to compute
  the partitions again, and \code{\link{VegsoupPartition}} returns exactly the
  partition that was tested, also for methods that start at random
  (\code{"kmeans"}, \code{"FCM"} and \code{"KM"}), for method
  \code{"twinspan"} and for functions. The latter
  are selected by their name. This applies as long as plots, species,
  dissimilarity measure and standardization are not changed, and neither
  \code{seed}, \code{polish} nor further arguments are given. If argument
  \code{k} of \code{VegsoupPartition} is missing, the number of partitions with
  the highest value of OptimClass1 is used, if \code{method} is missing too, that
  of the best method.
}
\section{ Methods }{
  \describe{
	\item{ method }{
	  \code{ signature(x = "VegsoupOptimstride") }:
		retrieves the names of the computed method(s). These are the method
		arguments as accepted by \code{VegsoupPartition}.
	}
	\item{ stride }{
	  \code{ signature(x = "VegsoupOptimstride") }:
		returns the number of faithful species in each partition for all numbers
		of partitions.
	}
	\item{ threshold }{
	  \code{ signature(x = "VegsoupOptimstride") }:
		retrieves the threshold value set for the Fisher test.
	}
	\item{ threshold<- }{
	  \code{ signature(x = "VegsoupOptimstride", value = "numeric") }:
		sets another threshold and counts faithful species again.
	}
	\item{ optimclass1, optimclass2 }{
	  \code{ signature(x = "VegsoupOptimstride") }:
		return the values of OptimClass1 and OptimClass2 as a matrix.
	}
	\item{ getK }{
	  \code{ signature(x = "VegsoupOptimstride") }:
		the maximum number of partitions, the length of each stride.
	}
	\item{ peaks }{
	  \code{ signature(x = "VegsoupOptimstride") }:
		numbers of partitions with a local maximum of OptimClass1. The largest
		number is given if neighbouring values are equal. The last number of
		partitions is never a peak.
	}
	\item{ which.max }{
	  \code{ signature(x = "VegsoupOptimstride") }:
		the number of partitions with the highest value of OptimClass1 for each
		method.
	}
	\item{ plot }{
	  \code{ signature(x = "VegsoupOptimstride", y = "missing") }:
		plots the values, see \code{\link{plot-methods}}.
	}
  }
}

\value{
  \item{ OptimStride }{
  an object of class \code{\linkS4class{VegsoupOptimstride}}.
  }
  \item{ method }{
  character, the computed methods.
  }
  \item{ stride }{
  a list with an element for each method. Each nested list gives the number of
  significant indicator species (faithful species) in each partition for a
  particular number of partitions.
  }
  \item{ optimclass1, optimclass2 }{
  a matrix with dimnames. Rows are methods and columns are the respective
  numbers of partitions.
  }
  \item{ peaks }{
  a list with an element for each method, of length 0 if there are no peaks.
  }
  \item{ which.max }{
  a named vector, one element for each method.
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
\code{\linkS4class{VegsoupOptimstride}},
\code{\link{VegsoupPartition}},
\code{\link{predstride}}, \code{\link{predstrength}}, \code{\link{predregion}}, \code{\link{consensus}},
\code{\link{fidelity}}
}

\examples{
require(vegsoup)

# a dummy example using simulated data
x <- coenoflex(50, 100)

x <- OptimStride(x, k = 10, method = c("ward", "flexible", "pam"))

summary(x)

# get the computed clustering methods
method(x)

# the threshold of the Fisher test
threshold(x)

# matrix of results for OptimClass1
optimclass1(x)
boxplot(t(optimclass1(x)))

# partitions with at least 5 faithful species
optimclass2(x, threshold = 5)

# the number of faithful species for each partition and method
stride(x)
stride(x, method = "flexible") # for method flexible

# plot method for class VegsoupOptimstride
plot(x)
plot(x, method = "flexible")
plot(x, mode = 2) # OptimClass2
plot(x, mode = 3, method = "pam") # faithful species in each partition
plot(x, mode = 4) # several thresholds

# a more strict threshold
optimclass1(x, ft.threshold = 1e-5)
threshold(x) <- 1e-5
which.max(x)

# get k where the curve peaks
peaks(x)

# get k with the maximum number of faithful species
which.max(x)

# partition the object with that number and a method
k <- which.max(x)["pam"]
VegsoupPartition(x, k = k, method = "pam")

# the same in short
VegsoupPartition(x, method = "pam")

# compare with another method
average <- function (Xd, X, k) cutree(hclust(Xd, "average"), k)
y <- OptimStride(windsfeld, k = 6, method = list("ward", average = average))
optimclass1(y)
}
\keyword{ methods }
\keyword{ multivariate }

