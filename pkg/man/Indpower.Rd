\encoding{UTF-8}

\name{Indpower}
\docType{methods}

\alias{Indpower}
\alias{Indpower,Vegsoup-method}

\title{ Indicator Power of Species }
\description{
Calculates the indicator power of species according to Halme et al. (2009), the
congruence between the occurrences of an indicator and a target species.
}
\usage{
\S4method{Indpower}{Vegsoup}(obj, type, ...)
}

\arguments{
  \item{ obj }{
	A \code{Vegsoup*} object.
  }
  \item{ type }{
	numeric, has to be supplied. \code{0} returns the mean indicator power of each
	species, any other value the full matrix.
  }
  \item{ \dots }{
	not used, the arguments of \code{\link[vegan]{indpower}} are set by the method.
  }
}

\details{
  The method calls \code{\link[vegan:indpower]{indpower}} of package \pkg{vegan}
  with \code{as.logical(obj)}, i.e. the presence and absence of species in plots.
  Species are evaluated separately for each layer.
}

\value{
  For \code{type = 0} a named vector, the mean indicator power of each species
  for all others. Otherwise a \code{"matrix"} with indicator species as rows
  and target species as columns. The diagonal is \code{NA}. Values are
  \code{NaN} for species that occur in all plots.
}

\references{
Halme, P., \enc{Mönkkönen}{Monkkonen}, M., Kotiaho, J.S., \enc{Ylisirniö}{Ylisirnio}, A.-L.
and Markkanen, A. (2009). Quantifying the indicator power of an indicator species.
Conservation Biology, 23:1008-1016.
}

\author{
Interfaced by Roland Kaiser for package \pkg{vegsoup} from function
\code{indpower} by \emph{Peter Solymos} in package \pkg{vegan}.
}

\seealso{
\code{\link{compspec}}, \code{\link{fidelity}}
}

\examples{
data(windsfeld)
# omit rare species
x <- windsfeld[ , colSums(windsfeld) > 20]

# mean indicator power of species
i <- Indpower(x, type = 0)
head(sort(i, decreasing = TRUE))

# species that are good indicators for Dryas octopetala
m <- Indpower(x, type = 1)
head(sort(m[ , grep("drya.octo", colnames(m))], decreasing = TRUE))
}

\keyword{ methods }
