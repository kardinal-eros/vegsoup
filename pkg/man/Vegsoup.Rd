\encoding{UTF-8}

\name{Vegsoup}

\alias{Vegsoup}

\alias{instantsoup}

\alias{plainsoup}

\alias{coenoflex}

\title{ Create an Object of Class Vegsoup }

\description{
  The provided creator functions build the basic data structures of
  \emph{Vegsoup*} objects from local \R objects. Shorthand functions
  are provided to collect data files from a folder or build an object
  from a simple community matrix only, with dummy variables created
  for missing data structures (taxonomic reference list, sites data and/or
  coordinates). Function \code{coenoflex} simulates a data set along
  gradients.

  \code{Vegsoup(...)} is the recommended user interface rather than the direct
  \code{new("Vegsoup", ....)} call.
}

\usage{
Vegsoup(x, y, z, coverscale, group, sp.points, sp.polygons,
        proj4string = "EPSG:4326", stringsAsFactors = TRUE,
        verbose = FALSE)

coenoflex(i = 30, j = 20, gradients = 2, seed = NULL, ...)

plainsoup(m, coverscale, layer = "0l", verbose = TRUE)

instantsoup(folder, sep = ";", dec = ",", coverscale)
}

\arguments{
  \item{ x }{
    object of class \code{\linkS4class{Species}} or
    \code{\linkS4class{SpeciesTaxonomy}}.
  }
  \item{ y }{
    object of class \code{\linkS4class{Sites}}.
  }
  \item{ z }{
    object of class \code{\linkS4class{Taxonomy}}. Can be missing if \code{x}
    is of class \code{'SpeciesTaxonomy'}.
  }
  \item{ m }{
    object that can be coerced to a matrix with plots as rows and species as
    columns. Column names are required. Values can be numbers, codes of a cover
    scale or logical. Zeros, missing values, empty strings, \code{"."} and
    \code{"-"} are absences.
  }
  \item{ layer }{
    layer code to be assigned.
  }
  \item{ folder }{
    Path to a folder with three csv files. One file named \code{species.csv}
    represents a table structure that can be coerced to class \code{'Species'} by
    simply calling \code{\link{species}("species.csv")}. Another file is coerced
    by \code{\link{sites}("sites.csv")} and the third one, a taxonomic reference
    list, is loaded via calls to \code{\link{taxonomy}("taxonomy.csv")}.
    For all these method the \code{character} dispatch is invoked
    (cp. \code{signature(obj = "character")} in the methods section for the
    respective method). If files for species and or sites
    carry the file suffix \emph{wide} separated with a blank,
    functions \code{\link{stackSpecies}} and \code{\link{stackSites}} are called.
  }
  \item{ coverscale }{
    Abundance scale of the observations. Possible choices include all
    definitions given by \code{\link{Coverscale}}. An error is raised if the data
    does not match the scale. Values of scale \code{"percentage"} must be numbers
    from 0 to 100, those of \code{"counts"} and \code{"frequency"} must not be
    negative. A comma is accepted as decimal sign. Function \code{plainsoup}
    derives the scale from the data if this argument is missing (see details).
  }
  \item{ group }{
    integer. A-priori grouping of plots, can be missing. See \code{\link{apriori}}.
  }
  \item{ proj4string }{
    Coordinate reference system of coordinates as character, defaults to
    \code{"EPSG:4326"} (see \code{\link{proj4string}} for details).
  }
  \item{ sp.points }{
    Points of class \code{"sf"} or \code{SpatialPointsDataFrame}. If missing, it is tried
    to obtain coordinates from argument \code{'y'}, the sites data. If
    coordinate information can not be successfully extracted, plots have no
    coordinates (\code{NA}), see \code{\link{coordinates}}. The object needs a column
    \code{plot} with an entry for each plot in \code{x}. Its coordinate
    reference system is retained, \code{proj4string} only applies if there is none.
  }
  \item{ sp.polygons }{
    Defunct, objects do not store polygons any more.
  }
  \item{ stringsAsFactors }{
    Convert character strings in \code{y} to factors.
  }
  \item{ sep }{
    See \code{\link{read.csv}} for parsing of csv files. Defaults are set
    according to \code{read.csv2}, also regarding \code{dec}!
  }
  \item{ dec }{
    See \code{read.csv}. 
  }
  \item{ i, j, gradients }{
    number of plots (\code{i}) and species (\code{j}) to simulate on
    1 or 2 \code{gradients}.
  }
  \item{ seed }{
    set random number generator to make results from methods reproducible.
  }  
  \item{ \dots }{
    Additional arguments.
  }
  \item{ verbose }{
    Show status reports during function call.
  }
}

\details{
  \code{Vegsoup()} is the constructor function to create a prototype
  object of class \verb{Vegsoup}. The first four arguments
  (\code{x, y, z, coverscale}) have to be specified. However, if argument
  \code{'x'} inherits from class "SpeciesTaxonomy", argument \code{'z'} can be
  left missing.
  
  The creator function does not allow to specify all slots of an
  \code{Vegsoup*} object, but rather tries to guess some of its contents.
  For example, if the sites data has variables exactly named longitude and
  latitude those will be used to extract coordinates from. For coordinates
  conforming to \code{proj4string = "EPSG:4326"} those have to be
  formatted as decimal degrees! See e.g. \code{\link[sp:char2dms]{char2dms}} to convert
  between formats.

  Function \code{plainsoup} is a utility function that requires a community
  matrix, but nothing more. This function is suitable if there is no further
  information on sample plots (sites or environmental data) and the taxonomic
  concept used.
  
  In order to build a \verb{Vegsoup} object dummy values have to be created.
  Note, those will not be informative! To be exact, the function will create
  a single site variable named \code{"X1"} with all values set to zero.
  \code{colnames(m)} are used as abbreviations (see \code{\link{abbr}}) as well
  as full scientific latin names (see \code{\linkS4class{Taxonomy}}).
  All observations are put on a single layer encoded by argument \code{layer}.
  Plots without any species are dropped with a warning.

  If argument \code{coverscale} is missing, \code{plainsoup} derives the cover
  (abundance) scale from the values of \code{m} by the first rule that applies:
  \itemize{
    \item{ logical values, or no other values than 1: \code{"pa"} }
    \item{ codes that are not numbers: the first scale of
      \code{\link{Coverscale}} that has all of them. It is an error if there
      is none. }
    \item{ integers up to 9: \code{"ordinal"} }
    \item{ other numbers up to 100: \code{"percentage"} }
    \item{ integers, some above 100: \code{"counts"} }
    \item{ numbers with decimals, some above 100: \code{"as.is"} }
  }
  This is a guess, because the same values can be valid for several scales. For
  example, integers up to 9 can also be counts, or codes of the scales of Domin or
  Braun-Blanquet. With \code{verbose = TRUE} the scale chosen and others that match
  are reported. Supply argument \code{coverscale} if the scale is known.

  Function \code{instantsoup} is a shorthand when data files are guaranteed to
  conform to some format that can be interpreted by the import functions
  \code{stackSpecies}, respectively \code{stackSites} or are valid to simple
  calls to class creator methods \code{\link{species}}, \code{\link{sites}}
  and \code{\link{taxonomy}} all with signature \code{'character'}. Arguments
  \code{'coverscale'} can be specified afterwards (\code{\link{coverscale<-}})
  if needed, defaults of class \code{\linkS4class{Vegsoup}} apply otherwise.
  The same is true for argument \code{'proj4string'}. The default for
  argument \code{'group'} is to create a dummy integer variable of ones.

  Function \code{coenoflex} creates a random community with one or two
  gradients and specified size (number of species and plots). Species have a
  Gaussian response to the gradients and counts follow a Poisson distribution. The
  \code{coenocline} function in package \pkg{coenocliner} (not needed by \pkg{vegsoup}) offers
  many more options. \code{coenocline} objects can be coerced to class \verb{Vegsoup}
  with the \code{as(obj, "Vegsoup")} coerce method. There are no groups in these
  data, see \code{\link{simsoup}} for data with a known number of groups.
}

\note{
  If you gain errors using \code{instantsoup}, try to create separate objects
  for classes \verb{Species}, \verb{Sites} and \verb{Taxonomy}. You may
  also want to call \code{"SpeciesTaxonomy"} for the first and last objects
  mentioned. Defaults for \code{sep} and \code{dec} passed to \code{read.csv}
  are set according to \code{read.csv2}!

  \code{instantsoup} expects a single file each with \code{"species"},
  \code{"sites"} and \code{"taxonomy"} in its name. An error is raised if one
  of them is missing.

  Function \code{coenoflex} is named after package \emph{coenoflex} by David W.
  Roberts, that is not available any more.
}

\section{ Warning }{
  All missing values that might result when casting \code{y} will be replaced
  by \code{NA}!

  If argument sp.points is supplied,
  the object must have a column named plot.

  When supplying argument \code{proj4string} ensure that
 \code{\link[sf]{st_crs}(proj4string)} works.
}

\value{
An object of class \code{\linkS4class{Vegsoup}}.
}

\author{ Roland Kaiser }

\seealso{
  \code{\linkS4class{Vegsoup}},
  \code{\link{stackSpecies}},
  \code{\link{stackSites}},
  \code{\link{as.matrix}},
  \code{\link{coverscale}},
  \code{\link{decostand}},
  \code{\link{vegdist}}
}

\examples{
# load example data
data(barmstein)
( x <- barmstein )
# this will open a browser window
\dontrun{quicklook(x)}
	
# for demonstration rebuild objects from its components 
X <- species(x)
xy <- coordinates(x)
Y <- stackSites(cbind(sites(x), longitude = xy[, "x"], latitude = xy[, "y"]),
                schema = "rownames")
Z <- taxonomy(x)

( x <- Vegsoup(X, Y, Z, "braun.blanquet") )

# Vegsoup object from community matrix only
# the dune data set
# see ?SpeciesTaxonomy for a more complete case
require(vegan)
data(dune)
( x <- plainsoup(dune, "domin") )
# cover scale derived from the data
( x <- plainsoup(dune) )
data(varespec)
coverscale(plainsoup(varespec))

# Vegsoup object from files in a folder
folder <- tempfile()
dir.create(folder)
data(barmstein)
w <- function (x, file) {
  write.csv2(x, file.path(folder, file), row.names = FALSE, quote = FALSE)
}
w(species(species(barmstein)), "species.csv")
w(cbind(plot = rownames(barmstein), sites(barmstein)), "sites wide.csv")
w(taxonomy(taxonomy(barmstein)), "taxonomy.csv")
( x <- instantsoup(folder) )

# the same in single steps
# columns are separated by semicolons, decimals are commas
X <- species(file.path(folder, "species.csv"), sep = ";", dec = ",")
Y <- stackSites(file = file.path(folder, "sites wide.csv"))
Z <- taxonomy(file.path(folder, "taxonomy.csv"), sep = ";", dec = ",")
( x <- Vegsoup(X, Y, Z, "braun.blanquet") )

# plot ordinations of simulated data
x <- coenoflex(100, 50, seed = 1)
plotPCO(x, thresh = 0.2)
plot(metaMDS(as.logical(x)))

# default dispatch 'as.matrix'
plot(decorana(x))

# promote to ordinal scale
coverscale(x) <- "ordinal"
table(species(coenoflex())$cov)

# order and coerce to a sparse matrix representation
vegdist(barmstein) <- "bray"
decostand(barmstein) <- "wisconsin"
as(seriation(barmstein, method = "packed"), "sparseMatrix")

# R-mode using mode argument, one of 'Q' or 'R'
as(as.logical(barmstein, mode = "R"), "sparseMatrix")
}

\keyword{ classes }

