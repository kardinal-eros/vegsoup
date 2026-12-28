\encoding{UTF-8}

\name{colSums}
\docType{methods}

\alias{colSums}
\alias{colSums,Vegsoup-method}

\alias{rowSums}
\alias{rowSums,Vegsoup-method}

\alias{rowMeans}
\alias{rowMeans,Vegsoup-method}

\alias{colMeans}
\alias{colMeans,Vegsoup-method}

\title{ Row and Column Sums for Objects of Class Vegsoup* }

\description{
Form row and column sums or means for the species matrix based on presence/absence and numeric matrices.
}

\usage{
\S4method{colSums}{Vegsoup}(x, na.rm = FALSE, dims = 1, typeof = "logical", ...)

\S4method{rowSums}{Vegsoup}(x, na.rm = FALSE, dims = 1, typeof = "logical", ...)

\S4method{colMeans}{Vegsoup}(x, na.rm = FALSE, dims = 1, typeof = "numeric", ...)

\S4method{rowMeans}{Vegsoup}(x, na.rm = FALSE, dims = 1, typeof  = "numeric", ...)
}

\arguments{
  \item{ x }{
	A \code{Vegsoup*} object.
  }
  \item{ na.rm, dims }{
	Not used. There are no missing values in a species matrix.
  }
  \item{ typeof }{
	The mode of the species matrix to compute values from, defaults to
	\code{"logical"} for \code{rowSums} and \code{colSums}. See
	\code{\link{as.matrix}} for details about argument \code{'typeof'}. The
	\code{rowMeans} and \code{colMeans} methods use \code{typeof = "numeric"}
	as the default. \code{typeof = "character"} is not supported by any
	of the functions.
  }
  \item{ \dots }{
	Arguments passed to the functions of the same name in package \pkg{base}.
  }
}

\details{
Note, the default behaviour (argument \code{typeof} is missing) operates on a presence/absence version of the species matrix as can be obtained by \code{as.logical(x)} or \code{as.matrix(x, typeof = "logical")}. On this basis \code{colSums} returns the number of occurrences of a species in the data set. The \code{rowSums} method returns the number of species with duplicated occurrences of species on different layers if there is more than one layer and at least a single species occurring in more than one layer! In this case correct species richness can be obtained with method \code{richness(obj, "sample")}.

The \code{colMeans} and \code{rowMeans} methods return means of species abundances over all plots and all species, respectively. Absences are taken into account as zeros. See \code{\link{average}} to obtain mean covers of plots where a species is present.
}

\value{
A named numeric vector, with a value for each plot (\code{rowSums}, \code{rowMeans}) or each species (\code{colSums}, \code{colMeans}).
}

\author{ Roland Kaiser }

\seealso{
\code{\link[base:colSums]{colSums}} in package \pkg{base}, \code{\link{as.matrix}} in package \pkg{vegsoup}, \code{\link{richness}}, \code{\link{layers}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# number of species per plot including layer replication
# default method defines typeof = "logical"
rowSums(x)

#   true species richness
richness(x, "sample")

#   sums of abundances per plot according to coverscale(x)
rowSums(x, typeof = "numeric")

# number of occurrences for each species (typeof = "logical")
colSums(x)

# sums of abundances for each species including layer replication
colSums(x, typeof = "numeric")

# mean abundances, also with layer replication!
m1 <- colMeans(x)

# combine all strata
x0 <- layers(x, collapse = "0l")
m2 <- colMeans(x0, typeof = "numeric")

m1[ grep("amel.oval", names(m1)) ]
m2[ grep("amel.oval", names(m2)) ]
}

\keyword{methods}

