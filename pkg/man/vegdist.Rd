\encoding{UTF-8}

\name{vegdist}
\docType{methods}

\alias{as.dist}
\alias{as.dist,Vegsoup-method}

\alias{vegdist}
\alias{vegdist,Vegsoup-method}

\alias{vegdist<-}
\alias{vegdist<-,Vegsoup,character-method}
\alias{vegdist<-,VegsoupPartition,character-method}

\alias{distconnected}
\alias{distconnected,Vegsoup-method}

\title{ Dissimilarity Matrices from \code{Vegsoup*} Objects }
\description{
Set or query the dissimilarity measure of an object (\code{vegdist}) and compute the dissimilarity matrix (\code{as.dist}) by internal calls to \code{\link[vegan:vegdist]{vegdist}} of \pkg{vegan}. Method \code{distconnected} is a wrapper for function \code{\link[vegan:distconnected]{distconnected}} also found in package vegan.
}

\usage{
\S4method{as.dist}{Vegsoup}(m, diag = FALSE, upper = FALSE)

\S4method{vegdist}{Vegsoup}(x, method = "bray", binary = FALSE, diag = FALSE,
	upper = FALSE, na.rm = FALSE, ...)

\S4method{vegdist}{Vegsoup,character}(x) <- value

\S4method{distconnected}{Vegsoup}(dis, toolong, trace)
}

\arguments{
  \item{ x, m, dis }{
	\code{Vegsoup*} object.
  }
  \item{ value }{
	A single character valid as argument \code{method} to function
	\code{\link[vegan:vegdist]{vegdist}} of \pkg{vegan}.
  }
  \item{ diag, upper }{
	logical. For \code{as.dist}, print the diagonal and the upper triangle of the
	matrix, see \code{\link[stats]{dist}}. Not used by \code{vegdist}.
  }
  \item{ method, binary, na.rm, \dots }{
	Not used. The method \code{vegdist(x)} only queries the measure, whereas
	\code{vegan::vegdist} is called by \code{as.dist(x)}.
  }
  \item{ toolong }{
	dissimilarities equal to or above this value are regarded as missing. Defaults
	to 1, see \code{\link[vegan]{distconnected}}.
  }
  \item{ trace }{
	logical. Print a summary of the connected groups, the default.
  }
}
\details{
  The default measure is \code{"bray"} (Bray-Curtis). It was \code{"euclidean"} up to
  version 0.3-17. Objects saved with these versions keep the measure they were saved with.
  Bray-Curtis dissimilarities need non-negative data. Set \code{"euclidean"} for
  standardizations that are meant for, or result in negative values, e.g.
  \code{"hellinger"}, \code{"chi.square"} and \code{"standardize"}. Note, the method returned by \code{decostand(x)} will be applied before
  calculation of the distance matrix. Use \code{vegdist(x)} to query which
  method is active for an object. The \code{print}, \code{show} and
  \code{summary} methods will report this value for a \code{Vegsoup*} object.
  
  If \code{vegdist} is reset using the replacement method \code{vegdist<-} for
  objects of classes \code{'VegsoupPartition'} and \code{'VegsoupPartitionFidelity'}
  the respective objects are recomputed as to honor the changed distance method.
  External partitions, a single cluster and partitions obtained by a user
  supplied function (with a warning) are retained. If the partition of an object
  of class \code{'VegsoupPartitionFidelity'} is recomputed, the fidelity values
  are dropped and an object of class \code{'VegsoupPartition'} is returned.

  Method \code{distconnected} is a simple wrapper for function
  \code{\link[vegan:distconnected]{distconnected}} in package
  \pkg{vegan} and checks for connectedness of dissimilarities.
}
\note{
  Values are those of \code{vegan::vegdist}, they are not rescaled. Measures such as
  \code{"euclidean"} and \code{"manhattan"} have no upper limit. Choose
  a measure bounded by 1, e.g. \code{"bray"} or \code{"jaccard"}, for methods that
  need dissimilarities, e.g. \code{\link{compspec}}, and for \code{distconnected}
  unless \code{toolong} is set to a suitable value.

  Dissimilarities of plots only are available. Use
  \code{vegan::vegdist(as.matrix(x, mode = "R"))} to compare species.
}
\value{
\code{as.dist} returns an object of class \code{"dist"} with an additional attribute \code{"mode"}, which is always \code{"Q"}.

\code{vegdist} returns a \code{"character"}, the distance index active for a \code{Vegsoup*} object.

\code{distconnected} returns an \code{"integer"} vector to identify connected groups of plots.
}
\author{
Roland Kaiser

\code{vegdist} and \code{distconnected} are methods for functions in package \pkg{vegan}.
}
\seealso{
\code{\link[vegan:vegdist]{vegdist}} in package \pkg{vegan}, \code{\link{decostand}}, \code{\link{coldiss}}
}
\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# query dissimilarity measure set for the object
vegdist(x)

# change the default 'bray'
vegdist(x) <- "jaccard"

( d <- as.dist(x) )
class(d)

# dissimilarity of presence/absence data
decostand(x) <- "pa"
as.dist(x)

# chi-square distances are obtained as euclidean distances
# of standardized data
decostand(x) <- "chi.square"
vegdist(x) <- "euclidean"
as.dist(x)

# replace vegdist method for VegsoupPartition object
x <- VegsoupPartition(barmstein, k = 2)
vegdist(x)
p1 <- partitioning(x)

# change vegdist
vegdist(x) <- "euclidean"
p2 <- partitioning(x)

table(p1, p2)

# dissimilarities of species
d <- vegan::vegdist(as.matrix(x, mode = "R"), "jaccard", binary = TRUE)
round(as.matrix(d)[1:5, 1:5], 2)

# connectivity of distances
distconnected(x)
}
\keyword{ methods }

