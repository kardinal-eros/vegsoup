\encoding{UTF-8}

\name{identical}
\docType{methods}

\alias{identical}

\alias{identical,Sites,Species-method}
\alias{identical,Species,Sites-method}
\alias{identical,SpeciesTaxonomy,Sites-method}
\alias{identical,Species,Taxonomy-method}

\title{ Compare Plots or Species of Data Objects }

\description{
Test if \code{Species}, \code{Sites} and \code{Taxonomy} objects match, i.e. if
they have the same plots or abbreviations. This is necessary to combine them to a
\code{\link{Vegsoup}} object.
}

\usage{
\S4method{identical}{Species,Sites}(x, y)

\S4method{identical}{Sites,Species}(x, y)

\S4method{identical}{SpeciesTaxonomy,Sites}(x, y)

\S4method{identical}{Species,Taxonomy}(x, y)
}

\arguments{
  \item{ x, y }{
	objects of the classes given in \sQuote{Usage}.
  }
}

\details{
Plots are compared if one of the objects is of class \code{Sites}, otherwise
abbreviations of species. The order does not matter. For all other classes
function \code{\link[base]{identical}} of package \pkg{base} is called.
}

\value{
\code{TRUE} if both objects have the same plots or abbreviations, \code{FALSE}
otherwise.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{intersect}}, \code{\linkS4class{Species}},
\code{\linkS4class{Sites}}, \code{\linkS4class{Taxonomy}}
}

\examples{
data(barmstein)
x <- species(barmstein)
y <- stackSites(sites(barmstein), schema = "rownames")
z <- taxonomy(barmstein)

# plots
identical(x, y)

# abbreviations
identical(x, z)

# some species are missing if plots are dropped
identical(species(barmstein[1:2, ]), z)
}

\keyword{methods}
