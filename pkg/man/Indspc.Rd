\encoding{UTF-8}

\name{compspec}
\docType{methods}

\alias{compspec}
\alias{compspec,Vegsoup-method}

\title{ Compositional Specificity of Species }

\description{
Calculates the mean similarity of all plots in which a species occurs. Species
with a high value are restricted to plots of similar composition.
}

\usage{
\S4method{compspec}{Vegsoup}(obj, method, ...)
}

\arguments{
  \item{ obj }{
	A \code{Vegsoup*} object.
  }
  \item{ method }{
   not used.
  }
  \item{\dots}{
	arguments passed to \code{\link[labdsv:compspec]{compspec}} in package
	\pkg{labdsv}, e.g. \code{numitr}, the number of random permutations.
  }
}

\details{
  The method uses the presence and absence of species in plots and the
  dissimilarities returned by \code{\link{as.dist}(obj)}. Similarity is taken as
  \code{1 - dissimilarity}, therefore a measure that is bounded by 1 is needed,
  e.g. \code{vegdist(obj) <- "bray"}. An error is raised if any value is greater
  than 1. See \code{\link[labdsv:compspec]{compspec}} for further details.
}

\value{
  An object of class \code{"compspec"}, a list with components \code{vals}, a
  \code{data.frame} with the mean similarity (\code{compval}), the number of
  occurrences (\code{numocc}) and the probability (\code{pval}) for each
  species, \code{quantiles}, the values expected for species with a given number
  of occurrences, and \code{mean}, the mean similarity of all plots.
}

\author{
Interfaced by Roland Kaiser for package \pkg{vegsoup} from function
\code{compspec} by \emph{David W. Roberts} in package \pkg{labdsv}.
}

\seealso{
\code{\link{fidelity}}, \code{\link{Indpower}}
}

\examples{
data(windsfeld)
x <- windsfeld
vegdist(x) <- "bray"
decostand(x) <- "pa"

r <- vegsoup::compspec(x)
r$mean

# species with at least 5 occurrences and the highest values
v <- r$vals[r$vals$numocc >= 5, ]
head(v[order(v$compval, decreasing = TRUE), ])
}
\keyword{ methods }

