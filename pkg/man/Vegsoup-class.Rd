\encoding{UTF-8}

\name{Vegsoup-class}
\Rdversion{1.1}

\docType{class}

\alias{Vegsoup-class}

\title{ Class Vegsoup }

\description{
  This is the foundation class of all \emph{Vegsoup*} objects.
}

\section{ Objects from the Class }{

Objects can be created by calls of the form \code{new("Vegsoup", ...)}, but
the user is encouraged to use the creator function \code{\link{Vegsoup}}.
See \code{\link{updateVegsoup}} to convert objects saved with package versions
before 0.3-0.

}
\section{ Slots }{
  \describe{
	\item{\code{species}:}{
	  Object of class \code{\linkS4class{Species}},
	  the species data in \emph{long} format.
	}
	\item{\code{sites}:}{
	  Object of class \code{"sf"} (package \pkg{sf}), a \code{data.frame} with
	  geometry. It holds the sites data in \emph{wide} format, developed from
	  class \code{\linkS4class{Sites}} in \emph{long} format. The geometry are
	  the locations of plots. Use \code{\link{sites}} to get a plain
	  \code{data.frame} and \code{\link{as.sf}} to keep the geometry.
	}
	\item{\code{taxonomy}:}{
	  Object of class \code{\linkS4class{Taxonomy}},
	  the taxonomic reference list.
	}
	\item{\code{coverscale}:}{
	  Object of class \code{\linkS4class{Coverscale}},
	  the description of the cover scale. See
	  \code{\linkS4class{Coverscale}} for details.
	}
	\item{\code{decostand}:}{
	  \code{character} or \code{NULL},
	  the standardization method, see \code{\link[vegsoup]{decostand}}.
	  Takes effect if \code{\link{as.matrix}} or \code{\link{as.dist}}
	  is called. The \emph{slot 'decostand'} is in fact of class
	  \code{decostand}, this class is not exposed to the user
	  and hence not documented.
	}
	\item{\code{dist}:}{
	  \code{character},
	  giving a method for \code{\link[vegsoup]{vegdist}}.
	  Takes effect in calls or dispatch of \code{\link{as.dist}}.
	}
	\item{\code{layers}:}{
	  \code{character},
	  containing the (vegetation) layers the object is structured by.
	  Ordered from top to bottom unless changed by \code{\link{layers<-}}, see
	  \code{\link{layers}}.
	}
	\item{\code{group}:}{
	  \code{integer},
	  a named vector of a-priori group assignments, all equal to one if none
	  were given. See \code{\link{apriori}}.
	}
  }
}

\section{ Methods }{

  Classes \code{\linkS4class{VegsoupOptimstride}},
  \code{\linkS4class{VegsoupPartition}} and
  \code{\linkS4class{VegsoupPartitionFidelity}} all extend class \verb{Vegsoup}.
  The methods presented in the following sections apply to all these classes.
  The combination of a species and a layer is called a (pseudo-)species.

  \describe{
%% 1
  \bold{ 1) Dimensions of the object (species matrix).}
	\item{dim}{
	  \code{signature(x = "Vegsoup")}:
	  returns matrix dimensions, the number of plots and (pseudo-)species.
	}
	\item{ncol}{
	  \code{signature(x = "Vegsoup")}:
	  the number of (pseudo-)species.
	}
	\item{nrow}{
	  \code{signature(x = "Vegsoup")}:
	  the number of plots.
	}
	\item{ncell}{
	  \code{signature(x = "Vegsoup")}:
	  the number of cells in the species matrix.
	}
	\item{fill}{
	  \code{signature(x = "Vegsoup")}:
	  the percentage of presences in the species matrix.
	}

%% 2
  \bold{ 2) Layer structure.}

	\item{layer}{
	  \code{signature(obj = "Vegsoup")}:
	  returns the layer for each species observation.
	}
	\item{layernumber}{
	  \code{signature(obj = "Vegsoup")}:
	  the layer of each column of the species matrix coded as integer.
	}
	\item{layers}{
	  \code{signature(obj = "Vegsoup")}:
	  returns the layers of an object, or modifies its layer structure if a
	  layer combination rule is supplied with argument \code{'collapse'}.
	}
	\item{layers<-}{
	  \code{signature(obj = "Vegsoup")}:
	  modifies the order of layers. This has effects on \code{as.matrix} and
	  similar.
	}

%% 3
  \bold{ 3) Cover scale.}
	\item{coverscale}{
	  \code{signature(obj = "Vegsoup")}:
	  returns the cover scale.
	}
	\item{coverscale<-}{
	  \code{signature(obj = "Vegsoup", value = "character")}:
	  sets the cover scale by supplying a name as recognized by the class
	  creator function \code{\link{Coverscale}}.

	  \code{signature(obj = "Vegsoup", value = "Coverscale")}:
	  sets the cover scale by supplying a \code{"Coverscale"} object.
	}
	\item{is.ordinal, is.continuous, is.occurrence}{
	  \code{signature(x = "Vegsoup")}:
	  test the type of the cover scale.
	}
	\item{BraunBlanquetReduce}{
	  \code{signature(obj = "Vegsoup")}:
	  reduces the 9 point Braun-Blanquet scale to 7 points.
	}

%% 4
  \bold{ 4) Standardization methods.}
	\item{decostand}{
	   \code{signature(obj = "Vegsoup")}:
	   returns the standardization method active for an object.
	}
	\item{decostand<-}{
	  \code{signature(obj = "Vegsoup", value = "character")}:
	   sets the standardization method active for an object. Note,
	   values of \emph{slot 'decostand'} have effect in \code{as.matrix} and
	   similar matrix methods.

	   \code{signature(obj = "Vegsoup", value = "NULL")}:
	   removes the standardization.
	}
	\item{sqrt, log1p, ^, vegtrans, vegtrans<-}{
	   transformation of cover values, see \code{\link{vegtrans}}.
	   It is stored together with the standardization.
	}

%% 5
  \bold{ 5) Dissimilarity/distance index.}
	\item{vegdist}{
	  \code{signature(x = "Vegsoup")}:
	  returns the dissimilarity/distance index set for an object.
	}
	\item{vegdist<-}{
	  \code{signature(x = "Vegsoup", value = "character")}:
	  set a distance measure for an object.
	}
	\item{distconnected}{
	  \code{signature(dis = "Vegsoup")}:
	  connectedness of dissimilarities.
	}
	\item{nndist}{
	  \code{signature(X = "Vegsoup")}:
	  nearest neighbours of plots.
	}
	\item{outlier}{
	  \code{signature(obj = "Vegsoup")}:
	  plots that are dissimilar to all others.
	}
%% 6
  \bold{ 6) Retrieve indices to species matrix.}
	\item{indices}{
	  \code{signature(x = "Vegsoup")}:
	  returns the locations (row and column pointers) and values of all
	  nonzero entries in a species matrix (see \code{as.matrix} method and
	  alike below).
	}
	\item{as.vector}{
	  \code{signature(x = "Vegsoup")}:
	  the species matrix as vector. Note, here the \code{'mode'} argument has
	  the meaning of the base \R function and specifies the storage mode of the
	  returned vector.
	}

%% 7
  \bold{ 7) Retrieve species matrix.}
	There are several ways to obtain the species matrix from a \code{Vegsoup*}
	object and all are based on the logic of object coercion. There are methods
	focused on a specific storage mode, as well as a generic \code{as.matrix}
	coercion method.
	\item{as.character}{
	  \code{signature(x = "Vegsoup")}:
	  returns a matrix of mode "character" with species abundances in the data
	  set's original scale.
	}
	\item{as.logical}{
	  \code{signature(x = "Vegsoup")}:
	  returns a matrix of mode "numeric" with zeros coding for species
	  absences and ones for presences.
	}
	\item{as.numeric}{
	  \code{signature(x = "Vegsoup")}:
	  returns a matrix of mode "numeric" with species abundances recoded
	  according to \code{coverscale(obj)}.
	}
	\item{as.matrix}{
	  \code{signature(x = "Vegsoup")}:
		retrieves a species matrix like those outlined above. Argument
		\code{typeof} specifies the mode of the returned matrix, one of
		\code{"character"}, \code{"numeric"} (the default) or \code{"logical"}.
		Use the additional argument \code{mode = "R"} with all four methods to
		transpose the matrix. See \code{\link{as.matrix}}.
	}
	\item{as.array}{
	  \code{signature(x = "Vegsoup")}:
	  returns a three dimensional array of plots, species and layers.
	}

%% 8
  \bold{ 8) Retrieve dissimilarity/distance matrix.}
	\item{as.dist}{
	  \code{signature(m = "Vegsoup")}:
	  compute a distance matrix as specified by \code{vegdist(obj)}.
	  See \code{\link{as.dist}}.
	}

%% 9
  \bold{ 9) Retrieve class slots.}
	Methods to access or replace the \code{'species'}, \code{'sites'}
	or \code{'taxonomy'} slots are:
	\item{species}{
	  \code{signature(obj = "Vegsoup")}:
	  returns the slot, an object of class
	  \code{\linkS4class{Species}}.
	}
	\item{species<-}{
	  \code{signature(obj = "Vegsoup", value = "Species")}:
	  assigns object of class \verb{Species} to an existing
	  \code{Vegsoup*} object. See \code{\link{species<-}}.
	}
	\item{sites}{
	  \code{signature(obj = "Vegsoup")}:
	  returns the sites data as \code{"data.frame"} (not \verb{Sites}) without
	  geometry.
	}
	\item{sites<-}{
	  \code{signature(obj = "Vegsoup", value = "data.frame")}:
	  replaces the sites data. The rownames of the value need to match
	  \code{rownames(obj)}. See \code{\link{sites<-}}.
	}
	\item{taxonomy}{
	  \code{signature(obj = "Vegsoup")}:
	  returns the slot, an object of class \code{\linkS4class{Taxonomy}}.
	}
	\item{taxonomy<-}{
	  \code{signature(obj = "Vegsoup", value = "SpeciesTaxonomy")}:
	  not implemented yet, returns the object unchanged with a warning.
	}
	\item{taxon}{
	  \code{signature(x = "Vegsoup")}:
	  the scientific names of species. See \code{\link{taxon}}.
	}
	Methods to access the locations of plots are:
	\item{SpatialPointsVegsoup}{
	  \code{signature(obj = "Vegsoup")}:
	  returns object of class \code{\link[sp:SpatialPointsDataFrame-class]{SpatialPointsDataFrame}}.
	}
	\item{as.sf}{
	  \code{signature(x = "Vegsoup")}:
	  returns sites data with geometry, an object of class \code{"sf"}.
	  See \code{\link{as.sf}}.
	}
	\item{vect}{
	  \code{signature(x = "Vegsoup")}:
	  as above, but returns an object of class \code{"SpatVector"}.
	}
	\item{apriori}{
	  \code{signature(obj = "Vegsoup")}:
	  returns a vector of a-priori group assignments. If not defined an
	  \code{"integer"} vector of ones.
	}

%% 10
  \bold{ 10) Names and species abbreviations.}
	\item{dimnames}{
	  \code{signature(x = "Vegsoup")}:
	  dimnames of the species matrix. See \code{\link{dimnames}}.
	}
	\item{rownames}{
	  \code{signature(x = "Vegsoup")}:
	  rownames of the species matrix, as well as of the sites data frame.
	}
	\item{rownames<-}{
	  \code{signature(x = "Vegsoup")}:
	  rename plots.
	}
	\item{colnames}{
	  \code{signature(x = "Vegsoup")}:
	  the column names of the species \code{"matrix"}.
	  See \code{\link{splitAbbr}}.
	}
	\item{names}{
	  \code{signature(x = "Vegsoup")}:
	  the column names of the sites \code{"data.frame"}.
	}
	\item{names<-}{
	  \code{signature(x = "Vegsoup", value = "character")}:
	  rename the columns of the sites \code{"data.frame"}.
	}
	\item{abbr}{
	  \code{signature(obj = "Vegsoup")}:
	  abbreviations used to encode species.
	}
	\item{splitAbbr}{
	  \code{signature(obj = "Vegsoup")}:
	  returns a \code{data.frame} with abbreviation, layer and scientific name
	  for each column of the species matrix. See \code{\link{splitAbbr}}.
	}

%% 11
  \bold{ 11) Extract and replace.}
	\item{[}{
	  \code{signature(x = "Vegsoup", i = "ANY", j = "ANY")}:
	  provides all common indexing operations allowed for class
	  \code{"matrix"}.
	}
	\item{subset}{
	  \code{signature(x = "Vegsoup")}:
	  select species by their scientific names. See \code{\link{subset}}.
	}
	\item{combine}{
	  \code{signature(x = "Vegsoup")}:
	  merge several species to a single one. See \code{\link{combine}},
	  also for \code{combined} and \code{uncombine} to list and restore them.
	}
	\item{compress}{
	  \code{signature(x = "Vegsoup")}:
	  drop all but the mandatory data. See \code{\link{compress}}.
	}
	\item{$}{
	  \code{signature(x = "Vegsoup")}:
	  access columns of sites data by name.
	}
	\item{$<-}{
	  \code{signature(x = "Vegsoup")}:
	  assign columns of sites data by name.
	}

%% 12
  \bold{ 12) Row and column aggregation.}
	\item{colSums}{
	  \code{signature(x = "Vegsoup")}:
	  returns \code{colSums(as.logical(obj))}, hence does not take
	  species abundance/cover values into consideration.
	}
	\item{rowSums}{
	  \code{signature(x = "Vegsoup")}:
	  returns \code{rowSums(as.logical(obj))}, same as above but for rows.
	}
	\item{colMeans}{
	  \code{signature(x = "Vegsoup")}:
	  returns \code{colMeans(as.numeric(obj))} of species
	  abundance/cover values.
	}
	\item{rowMeans}{
	  \code{signature(x = "Vegsoup")}:
	  returns \code{rowMeans(as.numeric(obj))}.
	}
	\item{richness}{
	  \code{signature(obj = "Vegsoup")}:
	  Conceptually similar to the methods outlined above, but tailored to
	  respect the layer structure of an object in a special way.
	  See \code{\link{richness}} for details.
	}

%% 13
  \bold{ 13) Reorder and sample.}
	\item{seriation}{
	  \code{signature(obj = "Vegsoup")}:
	  modifies order as to reflect a vegetation table.
	}
	\item{sample}{
	  \code{signature(x = "Vegsoup")}:
	  random samples and permutations.
	}
	\item{hcr}{
	  \code{signature(x = "Vegsoup")}:
	  heterogeneity-constrained random samples. See \code{\link{hcr}}.
	}

%% 14
  \bold{ 14) Plotting methods.}
	\item{plot}{
	  \code{signature(x = "Vegsoup", y = "missing")}:
	  a simple descriptive plot of the data set.
	}
	\item{hist}{
	  \code{signature(x = "Vegsoup")}:
	  histogram of the number of occurrences of species.
	}
	\item{coldiss}{
	  \code{signature(obj = "Vegsoup")}:
	  plots of the dissimilarity matrix.
	}

%% 15
  \bold{ 15) Spatial methods.}
	\item{coordinates}{
	  \code{signature(obj = "Vegsoup")}:
	  returns a \code{"matrix"} of coordinates.
	  See \code{\link{coordinates}}, also for \code{coordinates<-},
	  \code{proj4string}, \code{spTransform}, \code{project}, \code{bbox} and
	  \code{ext}.
	}
	\item{over}{
	  \code{signature(x = "Vegsoup")}:
	  overlay with polygons.
	}
	\item{extract}{
	  \code{signature(x = "SpatRaster", y = "Vegsoup")}:
	  values of a raster at the locations of plots.
	}
	\item{elevation}{
	  \code{signature(obj = "Vegsoup")}:
	  queries elevation for plot coordinates from web services.
	}
	\item{quicklook}{
	  \code{signature(obj = "Vegsoup")}:
	  opens an interactive map in a browser window.
	}

%% 16
  \bold{ 16) Summary methods.}
	\item{summary}{
	  \code{signature(object = "Vegsoup")}:
	  prints a summary.
	}
	\item{constancy, contingency}{
	  \code{signature(obj = "Vegsoup")}:
	  the relative and absolute frequency of species in the data set.
	  See \code{\link{constancy}}.
	}
	\item{quantile}{
	  \code{signature(x = "Vegsoup")}:
	  quantiles of species cover. See \code{\link{quantile}}.
	}
	\item{abundant}{
	  \code{signature(obj = "Vegsoup")}:
	  species with high constancy. See \code{\link{abundant}}.
	}
	\item{head}{
	  \code{signature(x = "Vegsoup")}:
	  returns the top rows of the species matrix.
	}
	\item{tail}{
	  \code{signature(x = "Vegsoup")}:
	  returns the bottom rows of the species matrix.
	}
	\item{taxalist}{
	  \code{signature(obj = "Vegsoup")}:
	  returns a complete list of species with corresponding abbreviations.
	}
	\item{relevee}{
	  \code{signature(obj = "Vegsoup")}:
	  returns the species and sites data of a single plot.
	}

%% 17
  \bold{ 17) Coerce methods.}
	\item{coerce}{
	  \code{signature(from = "Vegsoup", to = "dist")}:
	  same as \code{as.dist(obj)} (see above).

	  \code{signature(from = "Vegsoup", to = "list")}:
	  returns a list with components \code{'species'} (a matrix),
	  \code{'sites'} and \code{'taxonomy'}.

	  \code{signature(from = "Vegsoup", to = "matrix")}:
	  same as \code{as.matrix(obj)} (see above).

	  \code{signature(from = "Vegsoup", to = "data.frame")}:
	  same as \code{\link{as.data.frame}(obj)}.

	  \code{signature(from = "Vegsoup", to = "sparseMatrix")}:
	  returns the species matrix as sparse matrix (package \pkg{Matrix}), the
	  same applies for \code{to = "dsparseMatrix"}.

	  \code{signature(from = "Vegsoup", to = "sf")}:
	  same as \code{\link{as.sf}(obj)}. Coercion to classes
	  \code{"SpatVector"}, \code{"SpatialPoints"} and
	  \code{"SpatialPointsDataFrame"} is also available.
	  See \code{\link{coerce}} for all methods.
	}

%% 18
  \bold{ 18) Combine objects.}
	\item{bind}{
	  \code{signature(... = "Vegsoup")}:
	  combine/merge objects.
	}

%% 19
  \bold{ 19) Output methods.}
	\item{KML}{
	  \code{signature(x = "Vegsoup")}:
	  writes a KML file for visualization in Google Earth.
	}
	\item{write.verbatim}{
	  \code{signature(obj = "Vegsoup")}:
	  writes the species matrix including header information to a plain text
	  file.
	}

%% 20
  \bold{ 20) Miscellaneous.}
	\item{Indpower}{
	  \code{signature(obj = "Vegsoup")}:
	  congruence between indicator and target species.
	}
	\item{compspec}{
	  \code{signature(obj = "Vegsoup")}:
	  compositional indicator species analysis.
	}
  }
}

\author{ Roland Kaiser }

\seealso{
\code{\linkS4class{Species}},
\code{\linkS4class{Sites}},
\code{\linkS4class{Taxonomy}},
\code{\linkS4class{Coverscale}},
\code{\link{Vegsoup}},
\code{\link{instantsoup}},
\code{\link{coenoflex}}
}
\examples{
showClass("Vegsoup")

data(barmstein)
x <- barmstein

# 'dim' and all matrix methods refer to plots by species in layers
dim(x)
colnames(x)[1:3]

# the slots are retrieved by methods
species(x)
class(sites(x))
taxonomy(x)

# columns of the sites data
names(x)
x$expo

# subsets keep all data synchronized
y <- x[x$expo == "SE", ]
nrow(y)
rownames(sites(y))
nrow(taxonomy(y))
}
\keyword{ classes }
\keyword{ methods }

