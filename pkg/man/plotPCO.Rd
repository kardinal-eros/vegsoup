\encoding{UTF-8}

\name{plotPCO}
\alias{plotPCO}

\title{
Plot Principal Coordinates
}

\description{
Ordination plot with outliers marked.
}
\usage{
plotPCO(x, display = "sites", ...)
}
\arguments{
  \item{ x }{
  A \code{Vegsoup*} object
  }
  \item{ display }{
  See \code{\link[vegan:ordiplot]{ordiplot}}.
  }
  \item{ \dots }{
  Arguments \code{type} and \code{thresh} passed to \code{\link{outlier}}.
}
}
\details{
The ordination is computed by function \code{\link[vegan:dbrda]{capscale}} of package \pkg{vegan} from the species matrix (\code{\link{as.matrix}}), standardized as given by \code{\link{decostand}(x)}. Distances are always Euclidean, the measure set by \code{\link{vegdist}(x)} is not used. The first two axes are drawn. Plots identified as outliers by \code{\link{outlier}} are shown as red crosses, all others as circles.
}
\value{
Called for its side effect, returns \code{NULL}.
}
\author{ Roland Kaiser }

\seealso{
\code{\link{outlier}}, \code{\link[vegan:dbrda]{capscale}} and
\code{\link[vegan:ordiplot]{ordiplot}} in \pkg{vegan}
}

\examples{
require(vegsoup)

data(windsfeld)
x <- windsfeld
plotPCO(x, thresh = 0.3)

# presence/absence
decostand(x) <- "pa"
plotPCO(x, thresh = 0.3)
}

\keyword{ hplot }

