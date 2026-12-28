\encoding{UTF-8}

\name{windsfeld}
\docType{data}

\alias{windsfeld}

\title{ Alpine Vegetation }

\description{
A survey of wind exposed alpine vegetation developed on calcareous and siliceous
bedrock.
}

\format{
A \code{\linkS4class{Vegsoup}} object with 101 plots.
}

\source{
Species abundances were estimated adopting the nine-point Braun-Blanquet scale
(see \code{\link{Coverscale}}). Taxonomy of vascular plants agrees with Fischer
et al. (2008), lichens with \enc{Türk}{Tuerk} & Hafellner (2010) and bryophytes
with \enc{Köckinger}{Koeckinger} et al. (2012). On sample plots wf60 to wf70
no cryptogams were recorded. The data set has five layers \code{hl}, \code{ml},
\code{sl}, \code{tl1} and \code{tl2}, where hl means herb layer, ml moss
layer, sl shrub layer, tl1 lower tree layer and tl2 upper tree layer. Precise sampling locations are provided.

The sites data contains, among others, the variables:
\describe{
  \item{\code{altitude}}{altitude (m), obtained from the locations of plots with
  the digital elevation model of Austria (resolution 10 m, see \code{\link{elevation}}),
  not measured in the field}
  \item{\code{accuracy}}{horizontal accuracy of the location (m)}
  \item{\code{expo}, \code{slope}}{aspect and slope (degrees)}
  \item{\code{cov}, \code{tcov1}, \code{tcov2}, \code{scov}, \code{hcov}, \code{mcov}}{cover (\%)
  of all layers, the two tree layers, the shrub, the herb and the moss layer}
  \item{\code{htl1}, \code{htl2}, \code{hsl}, \code{hhl1}, \code{hhl2}}{heights of layers (m)}
  \item{\code{plsx}, \code{plsy}}{edge lengths of plots (m)}
  \item{\code{snowmelt}}{time of snowmelt}
  \item{\code{alliance}, \code{alliance.code}}{alliance and its code}
  \item{\code{association.abbr}}{abbreviated name of the association or community}
  \item{\code{soil}, \code{soil.depth}, \code{soil.comment}}{notes on soils, in German}
}

The data set is maintained in the repository
\url{https://github.com/kardinal-eros/vegsoup-data}, folder \file{windsfeld dta}.
}

\usage{
data(windsfeld)
}

\references{
Fischer, M., Oswald, K., and Adler, W. (2008). Exkursionsflora \enc{für Österreich}{fuer Oesterreich}, Liechtenstein und \enc{Südtirol}{Suedtirol}, 3rd edition. Biologiezentrum der \enc{Oberösterreichischen}{Oberoesterreichischen} Landesmuseen, Linz.

\enc{Türk}{Tuerk}, R. and Hafellner, J. (2010). Nachtrag zur Bibliographie der Flechten in \enc{Österreich}{Oesterreich}. In Ehrendorfer, F., editor, Biosystematics and Ecology Series, volume 27. Austrian Academy of Sciences Press.

\enc{Köckinger}{Koeckinger}, H., \enc{Schröck}{Schroeck}, C., Krisai, R. and Zechmeister, H. G. (2012). Checklist of Austrian Bryophytes, \url{https://moose.univie.ac.at/}.
}

\seealso{
  \code{\link{barmstein}}, \code{\link{berchtesgaden}}
}

\examples{
data(windsfeld)
windsfeld

# associations and alliances
table(windsfeld$alliance)

# occurrences in layers
table(layer(windsfeld))

# locations of plots
plot(coordinates(windsfeld), asp = 1)
}

\keyword{ datasets }

