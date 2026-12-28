\encoding{UTF-8}

\name{typical}
\docType{methods}

\alias{typical}
\alias{typical,VegsoupPartition-method}

\title{
Typical Samples of an Object of Class Vegsoup*
}
\description{
Identifies samples (plots) that typify partitions based on dissimilarity.
}
\usage{
\S4method{typical}{VegsoupPartition}(obj, k = 1, ...)
}
\arguments{
  \item{ obj }{
	An object inheriting from class \code{VegsoupPartition}. 
  }
  \item{ k }{
	integer. Number of typical plots to identify for each partition. Defaults to 1.
  }
  \item{ \dots }{
	arguments passed to \code{\link{as.dist}}.
  }
}
\details{
\code{typical} selects plots by two criteria. Silhouette analysis returns \code{k} samples with the largest positive silhouette width for each partition. Partana analysis returns the \code{k} samples with the highest mean similarity to the partition. Dissimilarities are those set by \code{\link{vegdist}(obj)}.
}
\value{
Returns a \code{list} with two components, or \code{NULL} if there is only a single partition.
\item{ partana }{
A \code{data.frame} with the partitions as rows and typical samples as columns.
}
\item{ silhouette }{
A \code{data.frame} as above.
}
}

\author{
  Uses function \code{typal} by David W. Roberts, taken from package \pkg{optpart}.
}

\seealso{
\code{\link{as.dist}}, \code{\link{silhouette}}, \code{\link{partana}}
}

\examples{
require(vegsoup)

data(windsfeld)
vegdist(windsfeld) <- "bray"
x <- VegsoupPartition(windsfeld, k = 3)

typical(x)

# three plots of each partition
(y <- typical(x, k = 3)$silhouette)

# species list of the most typical plot of partition 1
relevee(x, as.character(y[1, 1]))$species
}

\keyword{ methods }

