\encoding{UTF-8}

\name{berchtesgaden}

\alias{berchtesgaden}

\docType{data}

\title{ Grassland Survey in the National Park Berchtesgaden }

\description{
  A survey of montane and alpine grasslands in the National Park Berchtesgaden,
  Germany.
}

\format{
  A \code{\linkS4class{Vegsoup}} object with 340 plots and 453 species in two
  layers, herb layer (\code{hl}) and shrub layer (\code{sl}). The sites data
  contains, among others, the variables:
  \describe{
    \item{\code{cov}, \code{scov}, \code{hcov}, \code{mcov}}{cover (\%) of all layers,
    the shrub, the herb and the moss layer}
    \item{\code{hsl}, \code{hhl1}, \code{hhl2}}{heights of layers}
    \item{\code{bare}, \code{rock}, \code{stones}, \code{litter}, \code{dung}}{cover (\%)
    of bare soil, rock, stones, litter and dung}
    \item{\code{expo}, \code{slope}}{aspect and slope (degrees)}
    \item{\code{plsx}, \code{plsy}}{edge lengths of plots (m)}
    \item{\code{date}}{date of sampling}
  }
}
\source{
  Species abundances were recorded using the Domin scale (see
  \code{\link{Coverscale}}). Taxonomy of vascular plants agrees with Fischer et al.
  (2008). Precise sampling locations are provided.
}

\usage{
data(berchtesgaden)
}

\references{
Fischer, M., Oswald, K., and Adler, W. (2008). Exkursionsflora \enc{für Österreich}{fuer Oesterreich}, Liechtenstein und \enc{Südtirol}{Suedtirol}, 3rd edition. Biologiezentrum der \enc{Oberösterreichischen}{Oberoesterreichischen} Landesmuseen, Linz.
}
\seealso{
\code{\link{windsfeld}}, \code{\link{barmstein}}
}

\examples{
data(berchtesgaden)
berchtesgaden

# species richness of plots
summary(richness(berchtesgaden, "sample"))

# most frequent species
head(sort(colSums(berchtesgaden), decreasing = TRUE))
}

\keyword{ datasets }
