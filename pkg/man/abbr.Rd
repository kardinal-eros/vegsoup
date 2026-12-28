\encoding{UTF-8}

\name{abbreviations}
\docType{methods}

\alias{abbr}
\alias{abbr,Vegsoup-method}
\alias{abbr,Species-method}
\alias{abbr,Taxonomy-method}

\title{ Get Abbreviations used to Encode Species }

\description{
  Get the abbreviations (\emph{abbr}) used to encode scientific species names.
  There are methods for \verb{Species} and \verb{Taxonomy} classes, as well as for
  \verb{Vegsoup} objects.
}

\usage{
\S4method{abbr}{Vegsoup}(obj)

\S4method{abbr}{Species}(obj)

\S4method{abbr}{Taxonomy}(obj)
}

\arguments{
  \item{ obj }{
	a \code{Vegsoup*}, \code{Species} or \code{Taxonomy} object.
  }
}
\details{
  For \code{Vegsoup*} objects \code{abbr} returns the sorted unique
  abbreviations and for \code{Species} or \code{Taxonomy} objects column
  \code{abbr} of \emph{slot 'data'}. In a \code{Species} object an abbreviation is
  repeated for each observation.

  The column names of the species matrix additionally contain the layer, see
  \code{\link{splitAbbr}} to separate both.
}
\value{
a \code{character} vector.
}
\author{
Roland Kaiser
}
\examples{
require(vegsoup)
data(barmstein)

abbr(barmstein)

# one element for each observation
length(abbr(species(barmstein)))

# abbreviations and scientific names
head(cbind(abbr(taxonomy(barmstein)), taxon(barmstein)))

# species occurring in several layers have several column names
colnames(barmstein)[grep("amel.oval", colnames(barmstein))]
}
\seealso{
\code{\link{splitAbbr}},
\code{\link{taxon}},
\code{\link{colnames}},
\code{\link{layers}}
}
\keyword{ method }

