\encoding{UTF-8}

\name{decostand}
\docType{methods}

\alias{decostand}
\alias{decostand,Vegsoup-method}

\alias{decostand<-}
\alias{decostand<-,Vegsoup-method}
\alias{decostand<-,VegsoupPartition-method}
\alias{decostand<-,Vegsoup,character-method}
\alias{decostand<-,VegsoupPartition,character-method}
\alias{decostand<-,Vegsoup,NULL-method}
\alias{decostand<-,VegsoupPartition,NULL-method}
\alias{decostand<-,VegsoupPartitionFidelity,NULL-method}

\title{ Standardization Methods }

\description{
  This method provides the standardizations implemented in function
  \code{\link[vegan:decostand]{decostand}} of \pkg{vegan} plus one more.
  Only the species matrix will be affected by standardization.
}

\usage{
\S4method{decostand}{Vegsoup}(x)

\S4method{decostand}{Vegsoup}(x) <- value
}

\arguments{
  \item{ x }{
    \verb{Vegsoup*} object.
  }
  \item{ value }{
    \verb{character}. One or several methods of
    \code{\link[vegan:decostand]{vegan::decostand}}, e.g. \code{"total"},
    \code{"max"}, \code{"normalize"}, \code{"pa"}, \code{"chi.square"},
    \code{"hellinger"} or \code{"log"}, additionally \code{"wisconsin"} and
    \code{"cap"}. Use \code{NULL} to remove any standardization.
  }
}

\details{
  Standardization is often necessary before the species matrix is subject to
  analysis by a multivariate method. This can easily be achieved by setting
  \emph{slot 'decostand'} using the method of the same name.
  The standardization method will be applied when ever any method for that object
  requests a species matrix (see \code{\link{as.matrix}}). It is possible to
  supply more than one method and these are applied sequentially to the data
  (order matters). In fact, method \code{wisconsin} invokes a double
  standardization (\code{max} followed by \code{total}) as it is the case in
  \pkg{vegan}. Currently only the \code{method} argument of
  \code{vegan::decostand} is implemented, whereas argument \code{MARGIN} is not
  and the default of each method applies.

  A transformation of cover values, e.g. \code{sqrt(x)}, is set independently, see
  \code{\link{vegtrans}}. It is applied before the standardization, but after
  method \code{cap}.

  Method \code{cap} calculates cumulative abundance profiles (CAP, De
  \enc{Cáceres}{Caceres} et al. 2013). It is always applied first, any transformation and additional
  method follows. This standardization is
  especially suited for forest vegetation when vertical stand structure
  is available (vegetation layers). The value of a species in a layer is its
  cover in this layer plus its cover in all layers above, as in function
  \code{\link[vegclust]{CAP}} of package \pkg{vegclust}. The sum continues in
  all layers of the object below the lowest one where the species was observed.
  Hence, \code{as.numeric(x)} may have more columns than \code{ncol(x)}. Methods
  that return a result for each species in a layer are restricted to
  \code{colnames(x)}, and occurrences (\code{as.logical(x)}) are not affected.
  Sums can exceed 100 percent. The vertical order of layers is defined by their
  names (see \code{\link{layers}}), it does not depend on the order set by
  \code{layers(x) <- value}. If any layer has another name than the usual ones,
  \code{layers(x)} must be ordered from top to bottom.
}

\value{
 \describe{
  \item{ \code{decostand(x)} }{
    returns a character vector depending on the number of methods.
  }
  \item{ \code{decostand(x) <- value}}{
    sets the standardization method(s).
  }
 }
}
\references{
De \enc{Cáceres}{Caceres}, M., Legendre, P., He, F. 2013 Dissimilarity
measurements and the size structure of ecological communities.
\emph{Methods in Ecology and Evolution} \bold{4}, 1167--1177
}
\author{ Roland Kaiser }

\note{
  If the decostand method is redefined for an object of class
  \emph{VegsoupPartition} the object will be subject to revaluation as to honor
  the newly assigned decostand method. In this way it is possible to compare
  different standardizations with the same partitioning method. External
  partitions and a single cluster do not depend on standardization and are
  retained. Partitions obtained by a user supplied function are also retained,
  but a warning is given, because the function is not stored in the object.

  If the partition of an object of class \emph{VegsoupPartitionFidelity} is
  recomputed, the fidelity values are dropped and an object of class
  \emph{VegsoupPartition} is returned. Use \code{\link{fidelity}} to calculate
  them again. Setting \code{decostand(x) <- NULL} neither recomputes the
  partition nor drops the values of such objects.
}

\seealso{
\code{\link{as.matrix}},
\code{\link{as.dist}},
\code{\link{vegtrans}},
\code{\link{vegdist}},
\code{\link{coverscale}}
}
\examples{
data(barmstein)
x <- barmstein
	
# no standardization by default
decostand(x)

# divide by the total of each plot
decostand(x) <- "total"

# retrieve a standardized species matrix
range(as.numeric(x))
rowSums(x, typeof = "numeric")

# double standardization
decostand(x) <- c("hellinger", "standardize")
range(as.numeric(x))

# remove any standardization
decostand(x) <- NULL

# replace decostand method for VegsoupPartition object
# and recompute partitioning
x <- barmstein
decostand(x) <- "pa"
x <- VegsoupPartition(x, k = 2)

# revaluation
decostand(x) <- NULL
# revaluation again
decostand(x) <- "wisconsin"
# resetting with the same value invokes no recomputation
decostand(x) <- "wisconsin"

# cumulative abundance profiles (CAP)
data(windsfeld)
x <- windsfeld

# subset forest plots
x <- x[x$tcov1 != 0 | x$tcov2 != 0, ]

# layers are ordered from top to bottom
layers(x)

# select woody species
j <- c("lari.deci", "pinu.mugo", "sorb.aucu",
	"loni.caer.caer", "sali.appe", "pice.abie")
j <- unique(unlist(sapply(j, grep, colnames(x))))
x <- x[, j]

taxon(x)

# raw matrix
m1 <- as.numeric(x)

# cumulative abundance profiles
decostand(x) <- c("cap")

m2 <- as.numeric(x)

m1[,grep("lari.deci", colnames(m1)), drop = FALSE]
m2[,grep("lari.deci", colnames(m2)), drop = FALSE]

# there are additional columns
dim(m1); dim(m2)
}

\keyword{ methods }

