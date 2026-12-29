\encoding{UTF-8}

\name{Partitioning}
\docType{methods}

\alias{getK}
\alias{getK,VegsoupPartition-method}

\alias{partitioning}
\alias{partitioning,VegsoupPartition-method}

\alias{partitionNames}
\alias{partitionNames,VegsoupPartition-method}
\alias{partitionNames<-}
\alias{partitionNames<-,VegsoupPartition,character-method}
\alias{partitionNames<-,VegsoupPartition,NULL-method}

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
  the names of partitions (\code{partitionNames}),
  the number of samples per partition (\code{partitions}),  
  create a matrix of memberships of plots to partitions (\code{partitioningMatrix}),
  or tabulate all possible combinations of partitions (\code{partitioningCombinations}).
}

\usage{
\S4method{getK}{VegsoupPartition}(x)

\S4method{partitioning}{VegsoupPartition}(x)

\S4method{partitionNames}{VegsoupPartition}(x)

\S4method{partitionNames}{VegsoupPartition,character}(x) <- value

\S4method{partitions}{VegsoupPartition}(x)

\S4method{partitioningMatrix}{VegsoupPartition}(x)

\S4method{partitioningCombinations}{VegsoupPartition}(x, collapse)
}

\arguments{
  \item{ x }{
	\code{'VegsoupPartition'} object.
  }
  \item{ value }{
	Character vector of unique names, one for each partition in the order of
	their numbers. \code{NULL} removes names.
  }
  \item{ collapse }{
	Character to be used as separator in dimnames, defaults to \code{"+"}. Only
	punctuation characters are allowed. See \code{\link{regex}} in package
	\pkg{base} for details.
  }
}

\details{
Partitions are numbered, and may have names in addition.
\code{\link{VegsoupPartition}} takes them from argument \code{clustering} if this
is a grouping with meaningful values, e.g. names of syntaxa. Names follow the
partitions if these are renumbered, for example by indexing, \code{\link{bind}},
\code{\link{reorder}} or \code{\link{optsil}}. If \code{bind} finds the same name in
several objects a number is appended. \code{\link{isolate}} calls the new partition
\code{"isolated"}.
\code{\link{confusion}} and \code{\link{accuracy}} use names to compare partitions.
}

\value{
  \item{ getK }{
	returns an integer, the number of partitions.
  }
  \item{ partitioning }{
	returns a named vector of integers, the partition each plot belongs to.
  }
  \item{ partitionNames }{
	returns a character vector, the names in the order of the numbers of partitions.
	These are the numbers itself if there are no names.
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

# names of partitions
partitionNames(x)
partitionNames(x) <- c("dry", "wet")
partitionNames(x)[partitioning(x)]

data(windsfeld)
y <- VegsoupPartition(windsfeld, clustering = "alliance")
data.frame(name = partitionNames(y), plots = partitions(y))

# matrix of memberships
partitioningMatrix(x)

# matrix of possible combinations
partitioningCombinations(x)
}
\keyword{ methods }

