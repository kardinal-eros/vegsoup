\encoding{UTF-8}

\name{splitAbbr}
\docType{methods}

\alias{splitAbbr}
\alias{splitAbbr,Vegsoup-method}

\alias{decode}

\title{ Deparse Species Layer Replication of \code{Vegsoup*} Objects }

\description{
  Deparse the layer replications (pseudo-species) used as \code{colnames} in the
  species matrix of \code{Vegsoup*} objects into its components.
}

\usage{
\S4method{splitAbbr}{Vegsoup}(obj)

decode(x, obj)
}

\arguments{
  \item{ obj }{
    \verb{Vegsoup*} object.
  }
  \item{ x }{
    \verb{data.frame} or \verb{matrix} with rownames, a named \verb{list}, or a
    \verb{character} vector.
  }
}

\details{
  The \verb{splitAbbr} method decomposes the \code{colnames} of the species
  matrix into three components. The first giving the taxon abbreviation only
  (\verb{abbr}), the second the layer code (\verb{layer}) and the last
  component corresponds to the full taxon name (\verb{taxon}) as queried
  from \code{taxonomy(obj)}.

  The compound taxon key (\verb{abbr@layer}) can be accessed from the
  \code{rownames} of the resulting object. This is advantageous as it provides 
  an easy means of subsetting with \code{colnames(obj)}.

  \verb{decode} is equivalent to the above method, but works for base
  classes (see \sQuote{Examples}). However, an appropriate
  \code{\linkS4class{Vegsoup}} or \code{\linkS4class{Taxonomy}} object
  has to be supplied to query scientific taxon names.

  \code{\link{Vegsoup}} and \code{\linkS4class{Species}} construct these
  \emph{compound taxon abbreviations} by pasting \code{make.names(x)} and
  \code{layer} separated with \code{"@"}. To deparse the abbreviation and
  layer string \code{splitAbbr} should be used.
}

\value{
  For \code{splitAbbr} a \code{"data.frame"} with as many rows and in the same
  order as there are columns in the species matrix. Note, the method uses
  \code{invisible} when returning its results.

  For \code{decode} a \code{list} with components \code{abbr}, \code{layer} and
  \code{taxon}. The layer is \code{NA} if there is no layer in \code{x}.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{Vegsoup}},
\code{\linkS4class{Taxonomy}},
\code{\link{taxalist}},
\code{\link{taxon}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# deparse compound taxon and layer replicates
a <- splitAbbr(x)
head(a)

all.equal(rownames(a), colnames(x))

# get scientific taxa names for the columns of the species matrix
# as.matrix returns a species matrix from an 'Vegsoup' object
# we use mode = "R" for instantaneous matrix transposition 
m <- as.matrix(x, typeof = "character", mode = "R")
head(a[rownames(m), ])

# for a unique list of taxa
taxon(x)

# similar result but a matrix
head(taxalist(x, layered = TRUE))

# species matrix including taxon names and layers
m <- cbind(a[rownames(m), ], m)

# and this can be converted back to class 'Species'
( stackSpecies(m) )

# indexing of 'Vegsoup' object by supplying indices of the species matrix
# elements according to 'as.matrix' method
x[, rownames(a)[sample(1:ncol(x), 10)]]

# decode rownames of matrix ...
class(xx <- constancy(x))
decode(xx, x)
rownames(xx) <- apply(sapply(decode(xx, x)[c("taxon", "layer")], paste), 1, paste, collapse = "@")
head(xx)

# ... data.frame and Taxonomy object
class(xx <- splitAbbr(x))
decode(xx, taxonomy(x))

# character vector without layer encoded with '@'
decode(taxalist(x)$abbr, x)

# a named list
decode(spread(VegsoupPartition(x, k = 2)), x)
}

\keyword{ methods }

