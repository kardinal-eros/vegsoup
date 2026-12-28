\encoding{UTF-8}

\name{Species}
\docType{methods}

\alias{species,Vegsoup-method}

\alias{species<-}
\alias{species<-,Vegsoup,Species-method}
\alias{species<-,Vegsoup,SpeciesTaxonomy-method}
\alias{species<-,Species,data.frame-method}

\title{ Methods to Retrieve or Manipulate Slot Species of \code{Vegsoup*} Objects }
\description{
Accessor and replacement methods for the species data. These are stored in \emph{long format} as an object of class \code{\linkS4class{Species}}.
}
\usage{
\S4method{species}{Vegsoup}(obj)
\S4method{species}{Vegsoup,Species}(obj) <- value
\S4method{species}{Vegsoup,SpeciesTaxonomy}(obj) <- value

\S4method{species}{Species,data.frame}(obj) <- value
}

\arguments{
  \item{ obj }{
	A \code{Vegsoup*} object, or a \code{Species} object.
  }
  \item{ value }{
	An object of class \code{Species}, or a \code{data.frame} to replace
	abbreviations. See \sQuote{Details}.
  }
}
\details{
The \code{"species<-"} method for value class \verb{Species} can be used to take a subset of observations or to modify cover values (see \sQuote{Examples}). Plots and taxa not contained in \code{value} are dropped. Species that are not part of \code{taxonomy(obj)} and plots that not already exist can not be added, use \code{\link{bind}} or create a new object with \code{\link{Vegsoup}}. The method for value class \code{"SpeciesTaxonomy"} is not implemented yet, it gives a warning and returns \code{obj} unchanged.

The method for \code{Species} objects and value class \code{"data.frame"} replaces column \code{'abbr'}, e.g. for cases where there are no valid strings that match a reference list. \code{value} has to be a data.frame with two columns named \code{"abbr"} and \code{"taxon"}. Column \code{taxon} has to contain all values of column \code{abbr} in \code{obj}, these will be replaced by column \code{abbr} of \code{value}.
}
\value{
An object of class \code{\linkS4class{Species}}, or for the replacement methods an object of the same class as \code{obj}.
}

\author{ Roland Kaiser }

\seealso{
\code{\linkS4class{Vegsoup}}, \code{\linkS4class{Species}}, \code{\link[vegsoup:Extract by Index]{[}}
}

\examples{
require(vegsoup)

data(barmstein)
x <-  barmstein

# retrieve the species data of a Vegsoup object
spc <- species(x)
class(spc)
barplot(table(spc$cov))

# this is the number of all species observations over all plots and strata
n <- nrow(species(species(x)))

# a random sample
i <- sort(sample(n, 10))

# note, we (might) lose a plot, for sure we only get a subset of species
richness(x)
species(x)[i, ]

# now assign to Vegsoup object
species(x) <- species(x)[i, ]
richness(x)

# subset Vegsoup object by Species object
x <- y <- barmstein
n <- nrow(species(x))
# random subsample of 10 % of all recorded occurrences
species(y) <- species(x)[sample(1:n, ceiling(n * 0.1))]

dim(x)
dim(y)

# modify cover values
z <- species(x)
z$cov[z$cov == "r"] <- "+"
species(x) <- z

# replace abbreviations, e.g. scientific names by valid strings
z <- species(x)
z$abbr <- taxonomy(x)$taxon[match(z$abbr, taxonomy(x)$abbr)]
species(z) <- data.frame(abbr = taxonomy(x)$abbr, taxon = taxonomy(x)$taxon)
z
}
\keyword{ methods }

