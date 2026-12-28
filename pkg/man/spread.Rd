\encoding{UTF-8}

\name{spread}
\docType{methods}

\alias{spread}
\alias{spread-methods}
\alias{spread,VegsoupPartition-method}
\alias{private}
\alias{private-methods}
\alias{private,VegsoupPartition-method}

\title{ Occurrences of Species in Partitions }
\description{
  Method \code{spread} lists all occurrences of species labeled by partition.
  \code{private} identifies the \emph{private} species, those occurring in a
  single partition only.
}
\usage{
\S4method{spread}{VegsoupPartition}(obj, condensed = FALSE)

\S4method{private}{VegsoupPartition}(obj)
}
\arguments{
  \item{ obj }{
    An object inheriting from \code{"VegsoupPartition"}.
  }
  \item{ condensed }{
    \code{logical}. If \code{TRUE} only return the unique partitions a species
    occurs in, otherwise each occurrence.
  }
}
\value{
  For \code{spread} a \code{"list"} with as many components as there are
  species-layer replicates (\code{ncol(obj)}). Each is a vector of partitions,
  named by plots if \code{condensed = FALSE}.

  For \code{private} a logical matrix with species-layer replicates as rows and
  partitions as columns. It is \code{TRUE} if the species is private to the
  partition.
}
\author{ Roland Kaiser }
\seealso{
\code{\link{shared}}, \code{\link{contingency}}, \code{\link{differential}},
\code{\linkS4class{VegsoupPartition}}
}
\examples{
require(vegsoup)

data(barmstein)
x <- VegsoupPartition(barmstein, k = 2)

head(spread(x), 3)

head(spread(x, condensed = TRUE), 3)

m <- private(x)
# number of private species in each partition
colSums(m)
# and their names
rownames(m)[m[ , 1]]
}
\keyword{ methods }

