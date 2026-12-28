\encoding{UTF-8}

\name{hist}

\alias{hist}
\alias{hist,Vegsoup-method}
\alias{hist,VegsoupPartition-method}
\alias{hist,VegsoupPartitionFidelity-method}

\title{ Histograms for \code{Vegsoup*} Objects }
\description{
  Plots a histogram of species occurrences, species richness or fidelity values
  depending on the class of the object.
}
\usage{
\S4method{hist}{Vegsoup}(x, ...)

\S4method{hist}{VegsoupPartition}(x, ...)

\S4method{hist}{VegsoupPartitionFidelity}(x, ...)
}
\arguments{
  \item{x}{
	\code{Vegsoup*} object.
  }
  \item{\dots}{
	arguments passed to \code{\link[graphics]{hist}} in package \pkg{graphics}.
  }
}
\section{Methods}{
  \describe{
	\item{\code{signature(x = "Vegsoup")}}{
	  number of occurrences of species, \code{colSums(x)}.
	}
	\item{\code{signature(x = "VegsoupPartition")}}{
	  number of species in partitions, \code{richness(x, "partition")}.
	}
	\item{\code{signature(x = "VegsoupPartitionFidelity")}}{
	  fidelity values of all species and partitions, \code{getStat(x)}.
	}
  }
}
\value{
  Invisibly returns an object of class \code{"histogram"}.
}
\author{ Roland Kaiser }
\seealso{
\code{\link{plot-methods}}, \code{\link{richness}}, \code{\link{fidelity}}
}
\examples{
data(windsfeld)
x <- windsfeld

# most species are rare
hist(x, main = "", xlab = "Number of occurrences")

x <- VegsoupPartition(x, k = 10)
hist(x, main = "", xlab = "Number of species in partitions")

x <- fidelity(x, verbose = FALSE)
hist(x, breaks = 50, main = "", xlab = "Phi coefficient")
}
\keyword{ methods }
\keyword{ hplot }
