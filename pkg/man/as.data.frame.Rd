\encoding{UTF-8}

\name{as.data.frame}
\docType{methods}

\alias{as.data.frame}
\alias{as.data.frame,Vegsoup-method}
\alias{as.data.frame,Sites-method}

\title{ Coerce to data.frame }

\description{
  Joins all data of a \code{Vegsoup*} object to a single \code{"data.frame"}, a
  format required by many \R functions, e.g. for modeling and plotting.

  The method for objects of class \code{Sites} reshapes the data to wide format,
  it is the reverse of \code{\link{stackSites}}.
}

\usage{
\method{as.data.frame}{Vegsoup}(x, ...)

\method{as.data.frame}{Sites}(x, ...)
}

\arguments{
  \item{ x }{
	\code{Vegsoup*} or \code{Sites} object.
  }
  \item{ \dots }{
	not used.
  }
}

\details{
  For Vegsoup objects, the \code{as.data.frame} method is essentially a database
  join operation. Unlike the data stored in a \code{Vegsoup*} object, the returned data frame
  has redundancy (e.g. as many rows by plot as there are species). Note, it does
  not contain the species matrix, see \code{\link{as.matrix}}.
}

\value{
  A \code{"data.frame"}. For \code{Vegsoup*} objects it has one row for each
  observation of a species (\code{nrow(species(x))}) and all columns of the
  species data (\code{plot}, \code{abbr}, \code{layer}, \code{cov}), the sites
  data, the coordinates (\code{x} and \code{y}) and the taxonomy.

  For \code{Sites} objects it has one row for each plot and one column for each
  variable, plots are given as rownames. Values are converted to a suitable type.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{as.matrix}}, \code{\link{sites}}, \code{\link{stackSites}}
}

\examples{
require(vegsoup)
data(barmstein)

#	for Vegsoup objects
class(as(barmstein, "data.frame"))
class(as.data.frame(barmstein))

x <- as.data.frame(barmstein)
nrow(x)
names(x)

#	occurrences by family and layer
table(x$family, x$layer)

#	automatic dispatch, note the plots are weighted by their number of species
lm(hcov ~ scov, data = barmstein)
#	use the sites data for a model with one observation per plot
lm(hcov ~ scov, data = sites(barmstein))

#	for Sites objects
#	create a dummy object first
y <- data.frame(
		plot = rep(1:3, each = 3),
		variable = rep(rep(paste0("var", 1:3)), times = 3),
		value = rnorm(3 * 3))

y <- sites(y)

as.data.frame(y)
}

\keyword{ methods }

