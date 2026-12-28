\encoding{UTF-8}

\name{isolate}
\docType{methods}

\alias{isolate}
\alias{isolate,VegsoupPartition-method}

\title{ Manually Modify Partitions }

\description{
Move one or more plots to a new partition.
}

\usage{
\S4method{isolate}{VegsoupPartition}(x, plot, ...)
}

\arguments{
  \item{ x }{
    \code{VegsoupPartition} object.
  }
  \item{ plot }{
    character. The name(s) of the plot(s) to force into a new partition. Any other
    type is silently ignored and \code{x} is returned unchanged.
  }
  \item{ \dots }{
    Currently not used.
  }
}

\details{
The number of partitions \code{getK(x)} is increased by one. All plots given are
moved to a single new partition, which gets the highest number. Call the
method repeatedly to obtain a partition for each of them. The partitions the plots
belonged to must not become empty, i.e. at least one other plot has to remain.

Use \code{VegsoupPartition(x, clustering = value)} with a modified copy of
\code{\link{partitioning}(x)} for any other changes.
}

\value{
An object of class \code{\linkS4class{VegsoupPartition}}.
}

\author{
   Roland Kaiser
}

\seealso{
\code{\link{VegsoupPartition}}, \code{\link{partitioning}}, \code{\link{outlier}}
}

\examples{
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 2)
partitions(x)

# separate two plots
xx <- isolate(x, rownames(x)[c(1, 5)])

getK(xx)
partitions(xx)
rownames(partition(xx, 3))
}

\keyword{ methods }

