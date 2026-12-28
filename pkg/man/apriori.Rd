\encoding{UTF-8}

\name{apriori}
\docType{methods}

\alias{apriori}
\alias{apriori,Vegsoup-method}

\title{ Grouping Variable of \code{Vegsoup*} Objects }
\description{
Returns the a-priori grouping of plots that was supplied when the object was
created, that is \emph{slot 'group'}.
}

\usage{
\S4method{apriori}{Vegsoup}(obj)
}

\arguments{
  \item{ obj }{
    A \code{Vegsoup*} object.
  }
}

\details{
  Supply argument \code{group} of function \code{\link{Vegsoup}} to define a
  grouping. The information is not used by any method of the package, but can be
  passed to argument \code{clustering} of \code{\link{VegsoupPartition}}.
}

\value{
  a named vector of integers, all equal to one if no groups have been defined.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{partitioning}}, \code{\link{Vegsoup}}
}

\examples{
require(vegsoup)
data(barmstein)

x <- barmstein
apriori(x) # no groups defined

# define groups when the object is created
y <- Vegsoup(species(x), stackSites(sites(x), schema = "rownames"), taxonomy(x),
             coverscale = coverscale(x), group = c(1, 1, 2, 2, 3, 3))
apriori(y)

# use them as partitions
VegsoupPartition(y, clustering = apriori(y))
}
\keyword{ methods }

