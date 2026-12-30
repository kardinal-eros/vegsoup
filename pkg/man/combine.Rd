\encoding{UTF-8}

\name{combine}
\alias{combine}
\alias{combined}
\alias{uncombine}

\title{ Combine and restore taxa }

\description{
Combine two or more taxa by selecting scientific species names, list combined taxa, and restore them.
}

\usage{
combine(x, y, z)

combined(x)

uncombine(x, taxon)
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
  \item{ taxon }{
   \code{character}. Scientific names of combined taxa to restore, as in column \code{taxon} of \code{combined(x)}. All combined taxa are restored if missing.
  }
}

\details{
This utility function can be used to perform taxonomic aggregation.
Argument \code{y} defines the taxa to be combined (list element \code{from}) and a \emph{new} taxonomic description of that aggregation (list element \code{to}).
Argument \code{z} holds the \emph{new} abbreviation (see class \code{\linkS4class{Taxonomy}}) for the aggregated taxon and a taxonomic description of that aggregation (cp. argument \code{y}).
Element \code{z} can also be missing. In this case \code{y$to} is queried from \code{taxonomy(x)}. This is the case if a lower level taxon (a subspecies) is combined with the higher level nominate form (s.lat., Genus species ssp. subspecies = Genus species s.lat.).
If \code{z$taxon} equals an existing entry in \code{taxonomy(x)}, this taxon takes part in the combination, whether it is given in \code{y$from} or not. It is an error if \code{z$abbr} belongs to a taxon that is not combined.

If the taxa to be combined occur in the same layer of a plot their covers are summed. A message is given if the sum exceeds 100. For ordinal scales the sum is limited to the maximum of the cover scale, for percentages to 100. For ordinal scales, codes are converted to percent cover beforehand and the sum is converted back to the code of the class limits of the scale.

The original data of combined taxa are kept in the object. \code{combined} lists them, and \code{uncombine} restores them, with the covers they had before. What has been done to the object in the meantime is respected: only plots and layers that are still part of the object are restored, and changes of plot names (\code{\link{rownames<-}}), layers (\code{\link{layers}}) and the cover scale (\code{\link{coverscale<-}}) apply to the original data too. Objects can be subsetted, classified or combined with others by \code{\link{bind}}. Edits of the cover values of a combined taxon are lost when it is restored.

Taxa can be combined repeatedly. If a combined taxon became part of another one, the latter has to be restored too. Taxa that were combined with package versions before 0.3-36 can't be restored. The records are part of slot \code{taxonomy} and are lost if this slot is replaced by a table of taxa.
}

\value{
  \code{combine} and \code{uncombine} return an object of the same class as \code{x}. Partitions and other slots of the object are not changed. Results of \code{\link{fidelity}} are not calculated anew.

  \code{combined} returns a \code{data.frame} with a row for each original taxon and columns \code{taxon} and \code{abbr}, the taxon it was combined to, and \code{from} and \code{from.abbr}, the original taxon.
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

# list what was combined, and restore it
combined(xx)
xx <- uncombine(xx)
taxon(xx, "Teucrium")
all(as.character(xx) == as.character(x))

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
xx <- combine(x, y)
taxon(xx, "Biscutella")

# select taxa to restore, here after a classification and in a part of the data
xx <- VegsoupPartition(xx, k = 4)
xx <- uncombine(partition(xx, 1), "Biscutella laevigata s.lat.")
taxon(xx, "Biscutella")

}
\seealso{
\code{\link{layers}}, \code{\link{taxon}}
}
\keyword{ methods }

