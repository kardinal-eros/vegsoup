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
	integer. Number of typal species/clusters to identify. Defaults to 1.
  }
  \item{ \dots }{
	currently not used.
	%additional arguments passed to \code{\link{as.dist}}. 
  }
}
\details{
Typical calculates two versions of typal species. Silhouette analysis returns \code{k} samples with the largest positive silhouette width for each partition. Partana analysis returns the \code{k} samples with the highest mean similarity to the partition.
}
\value{
Returns a \code{list} with two components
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
\code{\link{as.dist}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- VegsoupPartition(barmstein, k = 2)

typical(x)
}

\keyword{ methods }

