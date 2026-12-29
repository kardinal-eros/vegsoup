\encoding{UTF-8}

\name{vegtrans}
\docType{methods}

\alias{vegtrans}
\alias{vegtrans,Vegsoup-method}

\alias{vegtrans<-}
\alias{vegtrans<-,Vegsoup,character-method}
\alias{vegtrans<-,VegsoupPartition,character-method}
\alias{vegtrans<-,Vegsoup,NULL-method}

\alias{sqrt,Vegsoup-method}
\alias{log1p,Vegsoup-method}
\alias{^,Vegsoup,numeric-method}

\title{ Transformation of Cover Values }

\description{
  Transforms cover values with the square root, a power or the logarithm, using
  the syntax known from numbers. This complements \code{\link{decostand}}, that
  standardizes the species matrix by totals of rows or columns.
}

\usage{
\S4method{sqrt}{Vegsoup}(x)

\S4method{log1p}{Vegsoup}(x)

\S4method{^}{Vegsoup,numeric}(e1, e2)

\S4method{vegtrans}{Vegsoup}(x)

\S4method{vegtrans}{Vegsoup,character}(x) <- value
}

\arguments{
  \item{ x, e1 }{
    \verb{Vegsoup*} object.
  }
  \item{ e2 }{
    \verb{numeric}. The exponent, a single number that is not negative.
  }
  \item{ value }{
    \verb{character}. One or several of \code{"sqrt"}, \code{"log1p"} or a power,
    e.g. \code{"^0.25"}. Use \code{NULL} to remove any transformation.
  }
}

\details{
  Transformations reduce the weight of dominant species. Wildi (2017) uses
  powers \eqn{x' = x^y}{x' = x^y}: the smaller the exponent, the more equal are the
  species, and an exponent of 0 results in presence/absence.
  Function \code{log1p} calculates \eqn{\log(1 + x)}{log(1 + x)}. There is no method
  for \code{log}, because covers below 1 percent have negative logarithms.

  The transformation is a property of the object, as it is the case with
  \code{\link{decostand}} and \code{\link{vegdist}}. It applies whenever a numeric
  species matrix or a dissimilarity matrix is requested (see
  \code{\link{as.matrix}} and \code{\link{as.dist}}). The cover values stored in the
  object, the cover scale and typeset tables do not change. Absent species always
  remain absent, and occurrences (\code{as.logical(x)}) are not affected.

  The order is fixed: method \code{"cap"} of \code{decostand} is applied first, then
  the transformation, and finally all other methods of \code{decostand}. For
  example, the square root followed by method \code{"normalize"} is the same as
  method \code{"hellinger"}.

  Transformations accumulate, \code{sqrt(sqrt(x))} is the same as \code{x^0.25}.
  Hence, running \code{x <- sqrt(x)} twice transforms twice. In contrast,
  \code{vegtrans(x) <- "sqrt"} replaces any former transformation.

  Methods that need the original cover values ignore the transformation:
  \code{\link{abundant}}, \code{\link{quantile}} with \code{coverscale = TRUE}
  and method \code{"TCR"} of
  \code{\link{fidelity}}.
}

\value{
  \code{sqrt}, \code{log1p}, \code{^} and the replacement method return the object
  with the transformation set. \code{vegtrans(x)} returns a character vector with
  the steps in the order they are applied, or \code{NULL} if there is none.
}

\references{
Wildi, O. 2017. Data Analysis in Vegetation Ecology. 3rd ed. CABI, Wallingford.
}

\author{ Roland Kaiser }

\note{
  If the transformation of an object of class \emph{VegsoupPartition} changes, its
  partitioning is recomputed with the same method. The rules are those given for
  \code{\link{decostand}}. Fidelity values are dropped if the partitioning is
  recomputed.
}

\seealso{
\code{\link{decostand}},
\code{\link{vegdist}},
\code{\link{as.matrix}},
\code{\link{coverscale}}
}

\examples{
data(windsfeld)
x <- windsfeld

# no transformation by default
vegtrans(x)

y <- sqrt(x)
vegtrans(y)
range(as.numeric(x))
range(as.numeric(y))

# cover scale and codes do not change
coverscale(y)
identical(as.character(x), as.character(y))

# other powers and the logarithm
vegtrans(x^0.25)
vegtrans(log1p(x))

# a standardization follows the transformation
decostand(y) <- "total"
range(rowSums(y, typeof = "numeric"))

# replace and remove
vegtrans(y) <- "^0.3"
vegtrans(y) <- NULL

# the partitioning is recomputed
p <- VegsoupPartition(x, k = 4)
table(partitioning(p), partitioning(sqrt(p)))
}

\keyword{ methods }
