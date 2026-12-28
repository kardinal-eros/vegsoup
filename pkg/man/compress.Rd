\encoding{UTF-8}

\name{compress}
\alias{compress}
\alias{compress,Vegsoup-method}

\title{ Compress Object and Retain Minimal Information }

\description{
  Set \code{\link{coverscale}(x) <- "pa"}, reduce columns of sites, collapse all layers
  (if present), and reduce content of taxonomy to only the mandatory columns.
}

\usage{
\S4method{compress}{Vegsoup}(x, retain)
}

\arguments{
  \item{ x }{
   \code{Vegsoup*} object.
  }
  \item{ retain }{
   character. Column(s) of the sites data to retain. Names not found are
   ignored.
  }
}

\details{
  If present, the method tries to retain columns \code{family} and \code{level}
  from \code{taxonomy(x)} and it will otherwise return just the mandatory columns \code{abbr} and \code{taxon}.
}

\value{
  returns an object of the same class as \code{x} with a single layer
  (\code{"0l"}). The sites data contains a variable \code{compress}, which is
  always \code{TRUE}, and the retained columns. If there are none, \code{cols}
  gives the number of columns that have been dropped.
}

\author{ Roland Kaiser }

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

compress(x)
head(compress(x))

y <- compress(x, retain = c("date", "cov"))
sites(y)

# objects need less memory
data(windsfeld)
object.size(compress(windsfeld)) / object.size(windsfeld)
}
\seealso{
\code{\linkS4class{Coverscale}},
\code{\link{coverscale}},
\code{\link{layers}}
}
\keyword{ methods }
