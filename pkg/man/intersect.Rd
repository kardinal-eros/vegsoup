\encoding{UTF-8}

\name{intersect}
\docType{methods}

\alias{intersect}

\alias{intersect,Sites,Species-method}
\alias{intersect,Species,Sites-method}
\alias{intersect,SpeciesTaxonomy,Sites-method}
\alias{intersect,Species,Taxonomy-method}

\title{ Common Plots or Species of Data Objects }

\description{
Returns the plots or abbreviations that \code{Species}, \code{Sites} and
\code{Taxonomy} objects have in common.
}

\usage{
\S4method{intersect}{Species,Sites}(x, y)

\S4method{intersect}{Sites,Species}(x, y)

\S4method{intersect}{SpeciesTaxonomy,Sites}(x, y)

\S4method{intersect}{Species,Taxonomy}(x, y)
}

\arguments{
  \item{ x, y }{
	objects of the classes given in \sQuote{Usage}.
  }
}

\details{
Plots are returned if one of the objects is of class \code{Sites}, otherwise
abbreviations of species. For all other classes function
\code{\link[base:sets]{intersect}} of package \pkg{base} is called.
}

\value{
A \code{character} vector of plots or abbreviations.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{identical}}, \code{\link{bind}}
}

\examples{
data(barmstein)
x <- species(barmstein[1:4, ])
y <- stackSites(sites(barmstein[3:6, ]), schema = "rownames")
z <- taxonomy(barmstein)

# plots
identical(x, y)
intersect(x, y)

# abbreviations
length(intersect(x, z))

# species that are missing
setdiff(z$abbr, intersect(x, z))
}

\keyword{methods}
