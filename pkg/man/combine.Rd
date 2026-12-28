\encoding{UTF-8}

\name{combine}
\alias{combine}

\title{ Combine taxa }

\description{
Combine two or more taxa by selecting scientific species names.
}

\usage{
combine(x, y, z)
}

\arguments{
  \item{ x }{
   \code{Vegsoup*} object.
  }
  \item{ y }{
  list. List elements should be named \code{from} and \code{to}. Entries need not to be named, but should otherwise be in that order.
  }
  \item{ z }{
   list. List elements should be named \code{abbr} and \code{taxon}, as in \code{taxonomy(x)}. Entries need not to be named, see above.
  }
}

\details{
This utility function can be used to perform taxonomic aggregation.
Argument \code{y} defines the taxa to be combined (list element \code{from}) and a \emph{new} taxonomic description of that aggregation (list element \code{to}).
Argument \code{z} holds the \emph{new} abbreviation (see class \code{\linkS4class{Taxonomy}}) for the aggregated taxon and a taxonomic description of that aggregation (cp. argument \code{y}).
Element \code{z} can also be missing. In this case \code{y$to} is queried from \code{taxonomy(x)}. This is the case if a lower level taxon (a subspecies) is combined with the higher level nominate form (s.lat., Genus species ssp. subspecies = Genus species s.lat.).
Note, if any \code{z$abbr} or \code{z$taxon} equals an existing entry in \code{taxonomy(x)} it has to be given in \code{y$from} (see \sQuote{Examples}, for Scapania).

If the taxa to be combined occur in the same layer of a plot their covers are summed. A message is given if the sum exceeds 100, which is then set to the maximum of the cover scale. For ordinal scales, codes are converted to percent cover beforehand and the sum is converted back to the code of the class limits of the scale.
}

\value{
  returns an object of the same class as \code{x}. Partitions and other slots of the object are not changed.
}

\author{ Roland Kaiser }

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# display all taxa
taxon(x)

# pool to a new ad hoc taxon 
y <- list(from = c("Teucrium chamaedrys ssp. chamaedrys", "Teucrium montanum"),
          to = "Teucrium chamaedrys/montanum")
z <- list(abbr = "teuc cham mont",
          taxon = "Teucrium chamaedrys/montanum")

# display taxa again
xx <- combine(x, y, z)
taxon(xx, "Teucrium")

# covers are summed
as.character(x[, grep("teuc", colnames(x))])
as.character(xx[, grep("teuc", colnames(xx))])

data(windsfeld)
x <- windsfeld

# pooling taxa with an existing taxon
taxon(x, "Scapania")
y <- list(from = c("Scapania aequiloba", "Scapania aspera",
          "Scapania curta agg."),
          to = "Scapania curta agg.")
z <- list(abbr = "scap curt aggr",
          taxon = y$to)
taxon(combine(x, y, z), "Scapania")

# we can omit z if y$to exists in the data set
taxon(x, "Biscutella")
y <- list(from = c("Biscutella laevigata ssp. laevigata"),
          to = "Biscutella laevigata s.lat.")
taxon(combine(x, y), "Biscutella")

}
\seealso{
\code{\link{layers}}, \code{\link{taxon}}
}
\keyword{ methods }

