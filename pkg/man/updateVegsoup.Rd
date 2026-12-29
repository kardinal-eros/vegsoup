\encoding{UTF-8}

\name{updateVegsoup}
\alias{updateVegsoup}

\title{ Convert Objects Created With Earlier Versions }

\description{
Convert \code{Vegsoup*} objects saved with earlier versions of the package to the
current class definition.
}

\usage{
updateVegsoup(x)
}

\arguments{
  \item{ x }{
	A \code{Vegsoup*} object, e.g. loaded from an \code{.rda} or \code{.rds} file.
  }
}

\details{
Before version 0.3-0 the locations of plots were stored in slots \code{sp.points}
and \code{sp.polygons}. Points are now the geometry of slot \code{sites}.
They are matched by the names of plots. Polygons are dropped.
Save polygons before conversion if they have been supplied by the user:
\code{attr(x, "sp.polygons")}. Variables \code{plsx} and \code{plsy} of the
sites data are retained.

Partitions created before version 0.3-24 obtain the slot for names of partitions,
see \code{\link{partitionNames}}.

Objects that are already up to date are returned unchanged.
}

\value{
An object of the same class as \code{x}.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{as.sf}}, \code{\link{sites}}
}

\examples{
data(barmstein)
# nothing to do
identical(updateVegsoup(barmstein), barmstein)

\dontrun{
x <- updateVegsoup(readRDS("old.rds"))
}
}
