\encoding{UTF-8}

\name{barmstein}

\alias{barmstein}

\docType{data}

\title{ Vegetation of a Rock Face }

\description{
A small data set of six vegetation plots recorded on the Barmsteine near Hallein,
Austria. It is used for demonstration and testing.
}

\format{
A \code{\linkS4class{Vegsoup}} object with 6 plots and 46 species in three layers,
shrub layer (\code{sl}), herb layer (\code{hl}) and moss layer (\code{ml}). Species
abundances are given in the extended Braun-Blanquet scale (see
\code{\link{Coverscale}}). The taxonomy contains the family of species. The sites
data contains the variables:
\describe{
  \item{\code{cov}, \code{tcov1}, \code{tcov2}, \code{scov}, \code{hcov}, \code{mcov}}{cover (\%)
  of all layers, the two tree layers, the shrub, the herb and the moss layer}
  \item{\code{htl1}, \code{htl2}, \code{hsl}, \code{hhl1}, \code{hhl2}}{heights of layers (m)}
  \item{\code{plsx}, \code{plsy}}{edge lengths of plots (m)}
  \item{\code{expo}, \code{slope}}{aspect and slope (degrees)}
  \item{\code{rock}, \code{bare}, \code{stones}}{cover (\%) of rock, bare soil and stones}
  \item{\code{date}}{date of sampling}
  \item{\code{accuracy}}{horizontal accuracy of the location (m)}
  \item{\code{elevation}}{elevation (m)}
}
}

\usage{
data(barmstein)
}

\seealso{
  \code{\link{windsfeld}}, \code{\link{berchtesgaden}}
}

\examples{
data(barmstein)
barmstein

# scientific names, families and layers of species
head(taxalist(barmstein, layered = TRUE))

# a single plot
relevee(barmstein, "bs01", format = TRUE)
}

\keyword{ datasets }
