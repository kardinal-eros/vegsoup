\encoding{UTF-8}

\name{abundant}
\docType{methods}

\alias{abundant}
\alias{abundant,Vegsoup-method}

\title{
Species with High Constancy
}
\description{
Returns the species with a constancy of at least \code{threshold} percent along
with their median cover.
}
\usage{
\S4method{abundant}{Vegsoup}(obj, threshold = 75, layers = FALSE, ...)
}
\arguments{
  \item{ obj }{
    A \code{Vegsoup*} object.
  }
  \item{ threshold }{
    numeric. Minimum constancy in percent.
  }
  \item{ layers }{
    logical. If \code{TRUE} evaluate species separately for each layer, if
    \code{FALSE} all layers are combined beforehand (see \code{\link{layers}}).
  }
  \item{ \dots }{
    currently not used.
  }
}

\details{
Constancy refers to all plots of the object, a partitioning is ignored. Use
\code{\link{partition}} to select a single partition. The median is obtained from
plots where the species occurs, see \code{\link{quantile}}.
}

\value{
A \code{data.frame} with a row for each species ordered by decreasing constancy.
Columns are \code{constancy} (percent), \code{labels}, the median expressed as
code of an ordinal cover scale, \code{cover}, the median cover, \code{taxon}, the
scientific name, and \code{layer}.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{constancy}}, \code{\link{decode}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

abundant(x) # with default values
abundant(x, threshold = 50) # threshold set to 50\% constancy
abundant(x, threshold = 75, layers = TRUE) # include layers

x <- VegsoupPartition(barmstein, k = 2)
abundant(x) # threshold applied over all partitions
abundant(partition(x, 1)) # for a selected partition
abundant(partition(x, 2), layers = TRUE) # for a selected partition with layers

# all partitions
sapply(1:getK(x), function (i) abundant(partition(x, i))$taxon)
}

\keyword{ methods }

