\encoding{UTF-8}

\name{shared}
\docType{methods}

\alias{shared}
\alias{shared,VegsoupPartition-method}

\title{ Shared Species }

\description{
  Compute a matrix showing percentages of shared species between partitions.
}

\usage{
\S4method{shared}{VegsoupPartition}(x)
}

\arguments{
  \item{ x }{
	 \code{VegsoupPartition} object.
  }
}

\details{
  The index is \eqn{100 J / (A + B)}{J/(A+B)*100}, where \eqn{J}{J} is the
  number of species that occur in both partitions, and \eqn{A}{A} and
  \eqn{B}{B} are the numbers of species in each of them. Note, the maximum is
  50 \% for partitions with exactly the same species. Multiply values by 2 to
  obtain the \enc{Sørensen}{Soerensen} index. See
  \code{\link[vegan]{designdist}} for other indices.
}

\value{
  an object of class \code{\link{dist}}.
}
\author{ Roland Kaiser }

\seealso{
\code{\link{spread}}, \code{\link{private}}, \code{\link{contingency}}
}
\examples{
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 4)

shared(x)

# Jaccard index
vegan::designdist(t(contingency(x) > 0), method = "J/(A+B-J)")
}
\keyword{ methods }

