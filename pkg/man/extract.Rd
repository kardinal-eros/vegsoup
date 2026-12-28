\encoding{UTF-8}

\name{Extract by Index}
\docType{methods}
\alias{Extract}

\alias{[}
\alias{[,Vegsoup,ANY,ANY,missing-method}
\alias{[,VegsoupPartition,ANY,ANY,missing-method}

\alias{partition}
\alias{partition,VegsoupPartition-method}

\title{ Indexing to Extract Values of a Vegsoup* Object }

\description{
  Extract plots, species or partitions of an object. There is no replacement
  method for \code{[}.
}

\usage{
\S4method{[}{Vegsoup,ANY,ANY,missing}(x, i, j, ... , drop = TRUE)

\S4method{[}{VegsoupPartition,ANY,ANY,missing}(x, i, j, ... , drop = TRUE)

\S4method{partition}{VegsoupPartition}(x, value)
}

\arguments{
  \item{ x }{
    \code{Vegsoup*} object, for \code{partition} a \code{VegsoupPartition} object.
  }
  \item{ i, j }{
    Rows (plots) and columns (species in layers) of the species matrix to
    extract. Either numeric (negative values drop elements), logical, or
    character (\code{\link{rownames}} and \code{\link{colnames}}). Missing values
    are not allowed.
  }
  \item{ \dots }{
    Not used.
  }
  \item{ drop }{
    Not used. The method will always return a valid \code{Vegsoup*} object!
  }
  \item{ value }{
    \code{integer}. Number(s) of the partitions to select. Partitions given as
    negative numbers are dropped. A logical vector needs a value for each
    partition.
  }
}

\details{
  The order of plots is changed according to \code{i}, whereas \code{j} only
  selects species. Species that do not occur in the selected plots and plots that
  have none of the selected species are dropped, also from the sites data and
  taxonomy. An error is raised if nothing is left.

  Any doubled indices are silently ignored.

  If only one plot is requested (e.g. \code{x[1, ]}) the \code{summary} and
  \code{show} methods additionally print a species list.
}

\value{
  An object of the same class as \code{x}.
}

\note{
  If all plots of a partition are dropped from an object of class
  \code{VegsoupPartition}, the number of partitions (\code{getK(x)}) is lowered
  and the remaining ones are renumbered consecutively, e.g.
  \code{partition(x, c(2,3))} returns partitions 1 and 2.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{names}} for operator \code{$}, \code{\link{species<-}} to select
species observations, \code{\link{seriation}}, \code{\link{reorder}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# index the species matrix and get new objects
# select rows, the plots
# first two plots
x[ 1:2, ]

# select columns (the species) including layer replicates
# 10 random species
x[ , sample(ncol(x), size = 10) ]

# select by name
x["bs01", ]
x[, grep("@ml", colnames(x))] # moss layer
# plots selected by a sites variable
x[x$scov > 20, ]

# reorder plots
rownames(x[order(x$elevation), ])

# remove species with less than three occurrences,
# exact if there is no layer replication
x[, colSums(x) >= 3]

any(colSums(x[, colSums(x) >= 3]) < 3)

# extract partitions
x <- VegsoupPartition(x, k = 3)
# extract partition 1
partition(x, 1)
# drop partition 2 and 3
partition(x, -c(2,3))
# extract partition 2 and 3, these are renumbered
partitioning(x)
partitioning(partition(x, c(2,3)))
}

\keyword{ methods }

