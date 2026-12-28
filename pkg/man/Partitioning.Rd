\encoding{UTF-8}

\name{Partitioning}
\docType{methods}

\alias{getK}
\alias{getK,VegsoupPartition-method}

\alias{partitioning}
\alias{partitioning,VegsoupPartition-method}

\alias{partitions}
\alias{partitions,VegsoupPartition-method}

\alias{partitioningMatrix}
\alias{partitioningMatrix,VegsoupPartition-method}

\alias{partitioningCombinations}
\alias{partitioningCombinations,VegsoupPartition-method}

\title{ Partitioning Vector of VegsoupPartition objects }

\description{
  Retrieve the number of partitions (\code{getK}),
  the partitioning vector (\code{partitioning}),
  the number of samples per partition (\code{partitions}),  
  create a matrix of memberships of plots to partitions (\code{partitioningMatrix}),
  or tabulate all possible combinations of partitions (\code{partitioningCombinations}).
}

\usage{
\S4method{getK}{VegsoupPartition}(x)

\S4method{partitioning}{VegsoupPartition}(x)

\S4method{partitions}{VegsoupPartition}(x)

\S4method{partitioningMatrix}{VegsoupPartition}(x)

\S4method{partitioningCombinations}{VegsoupPartition}(x, collapse)
}

\arguments{
  \item{ x }{
	\code{'VegsoupPartition'} object.
  }
  \item{ collapse }{
	Character to be used as separator in dimnames, defaults to \code{"+"}. Only
	punctuation characters are allowed. See \code{\link{regex}} in package
	\pkg{base} for details.
  }
}

\value{
  \item{ getK }{
	returns an integer, the number of partitions.
  }
  \item{ partitioning }{
	returns a named vector of integers, the partition each plot belongs to.
  }
  \item{ partitions }{
	returns a named vector of integers, the number of plots in each partition.
  }
  \item{ partitioningMatrix }{
	returns a \code{matrix} of zeros and ones where rows are plots and
	columns are partitions. Ones indicate to which partition a plot belongs.
  }
  \item{ partitioningCombinations }{
	returns a \code{matrix} of combinations where column names indicate a particular
	combination.
  }
}

\author{ Roland Kaiser }

\seealso{
\code{\link{VegsoupPartition}}, \code{\linkS4class{VegsoupPartition}},
\code{\link{singletons}}, \code{\link{partition}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- VegsoupPartition(barmstein, k = 2)

# number of partitions
getK(x)

# vector of assignments
partitioning(x)

# number of samples per partition
partitions(x)

# matrix of memberships
partitioningMatrix(x)

# matrix of possible combinations
partitioningCombinations(x)
}
\keyword{ methods }

