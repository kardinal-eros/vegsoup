% markup conventions
% arguments{} section: mode and/or type of argument terminated by a dot
% (e.g. \verb{character}. Any method ...)
% classes: \verb{class} or \code{\linkS4class{Vegsoup}}
% methods and functions: \code{function()}
% arguments: \code{argument}
% objects: \code{'objects'}
% slots: \emph{slot 'objects'}
% \R for the R system itself
% All of ‘% { } \’ should be escaped in LaTeX-like text

\encoding{UTF-8}

\name{vegsoup-package}
\docType{package}

\alias{vegsoup-package}
\alias{vegsoup}

\title{ An overview of the functions in this package }

\description{
The vegsoup package provides classes and methods to store and manipulate
vegetation data (spatial and temporal explicit species co-occurrence data). In
a certain respect it acts like a data base system. In fact, its data model is
very similar to the \emph{TurboVeg} XML interchange format
(see \code{\link{read.XML}}).

Vegetation data consists of at least two related tables -- a species or
community matrix and a table of measurements taken at a site (sampling unit or
\enc{relevé}{releve}). At the very least a sampling date is available. If
taxonomic identity or traits of species is a concern -- and it should be --  an
additional table has to be tightly linked to the species matrix. Moreover, if
spatial representation (plot coordinates) needs to be addressed another data
layer has to be included. In the most complete case, several independent \R
objects have to be managed. Indexing and manipulation easily get cumbersome in
this situation and the general workflow is hindered by a serious amount of code
that ensures linking of objects, for example when random subsets need to be
taken. Some \R packages address these issues, namely \pkg{mefa} and
\pkg{multitable} (package multitable was removed from the CRAN repository by
mid 2016). They do so by extending the \code{data.frame} concept. None of these
packages is spatially explicit nor do they handle cover scales commonly applied
in vegetation ecology and present in vegetation data bases.

The package provides novel functionality, but it also interfaces functions in
other packages, most important are \pkg{vegan} and \pkg{labdsv}. Functions by
David W. Roberts were taken from package \pkg{optpart}. These functions are
extended or their arguments are simplified, due to the inherent properties of
\verb{Vegsoup} objects. New function names were avoided whenever another package
already defines a suitable and meaningful name. Examples are
\code{\link{decostand}} and \code{\link{vegdist}}, which have extended meaning:
they do not return a matrix, but set or retrieve the method that takes effect
whenever a matrix is obtained from the object.

The \emph{vegsoup} term follows the tradition of strangely named functions in
the \pkg{vegan} package -- in particular \code{\link[vegan:vegemite]{vegemite}},
to give but one example, but also notice the \code{tabasco()} function.

This package should be mainly useful in the field of vegetation ecology,
vegetation mapping and classification, and phytosociology in particular.

}

\section{ Summary }{

The package implements classes for vegetation data (see \link{Vegsoup-class})
and supports

\itemize{
  \item a solid class that is capable to store all relevant information
  \item species data to be structured in layers/strata
  \item several cover scales and conversions thereof
  \item taxonomic treatment (possibly including species traits) and amendment
  \item selection of standardizations and transformations
  \item ad-hoc creation of species and dissimilarity/distance matrices
  \item indexing, extract, replace and sample operations
  \item row and column aggregation
  \item merging of objects
  \item coerce methods
  \item partitioning (clustering) methods
  \item validation and refinement of partitions
  \item indicator species analysis
  \item several table methods
  \item specialized import routines
  \item output methods (Latex, text files, spatial data)
  \item spatial methods
  \item plotting and visualization methods
}

There are several other packages depending on \pkg{vegsoup} that provide
additional functionality, \pkg{synoptic} and \pkg{evc} are examples. Type
\code{vignette("vegsoup")} for a guided tour through the package.
}

\section{ Creating Vegsoup objects and their base classes }{

\verb{Vegsoup} objects or their foundation classes (e.g.
\code{\linkS4class{Species}}, \code{\linkS4class{Sites}},
\code{\linkS4class{Taxonomy}}) can be created (1) from file
connections including data base views, (2) from local \R objects, (3) from
community simulations, (4) from plain text files (OCR-scans) or (5) from other
classes, with the following functions:

 \describe{
  \item{ \code{\link{Vegsoup}} }{
    main constructor function that demands the full specification
  }
  \item{ \code{\link{plainsoup}} }{
    supply just a community matrix but no further data elements, the cover scale is
    derived from the data if not given
  }
  \item{ \code{\link{instantsoup}} }{
    shorthand function when data files conform to some specific conventions
    (format)
  }
  \item{ \code{\link{coenoflex}} }{
    simulate a random community of specified size
  }
  \item{ \code{\link{simsoup}} }{
    simulate plots of a known number of groups
  }
  \item{ \code{\link{species}} }{
    constructor function for class \verb{Species}
  }
  \item{ \code{\link{sites}} }{
    constructor function for class \verb{Sites}
  }
  \item{ \code{\link{taxonomy}} }{
    constructor function for class \verb{Taxonomy}
  }
  \item{ \code{\link{SpeciesTaxonomy}} }{
    couple species data with a taxonomic reference list
  }
  \item{ \code{\link{stackSpecies}} }{
    reshape a vegetation table from wide to long format
  }
  \item{ \code{\link{stackSites}} }{
    as above, but for sites data
  }
  \item{ \code{\link{reshapeSpecies}} }{
    cast long to wide format with layer columns for class \verb{Species}
  }
  \item{ \code{\link{stackCoordinates}} }{
    collect spatial coordinates
  }
  \item{ \code{\link{read.verbatim}} }{
    read data from text arrays (OCR scans)
  }
  \item{ \code{\link{castFooter}} }{
    read rare species given in the footer of a published table
  }
  \item{ \code{\link{read.XML}} }{
    read data from XML files exported from the \emph{TurboVeg} data base
  }
 }

}

\section{ Derived objects from base class Vegsoup }{
The \pkg{vegsoup} package uses S4 classes that relate to each other by direct
inheritance. There are three classes derived from the base class \verb{Vegsoup}.
All methods defined for class \verb{Vegsoup} apply to them as well.

Class \code{\linkS4class{VegsoupPartition}} represents an object that is
\emph{partitioned} (clustered). It is created with function
\code{\link{VegsoupPartition}}.

Class \code{\linkS4class{VegsoupPartitionFidelity}} extends
\verb{VegsoupPartition}. It is the result of an indicator species analysis with
\code{\link{fidelity}} and additionally holds the values of the statistic for
each species and partition.

Class \code{\linkS4class{VegsoupOptimstride}} directly extends class
\verb{Vegsoup}. This class contains information on how a data set could be
partitioned.

 \describe{
  \item{ \code{\link{OptimStride}} }{
    compute a series of clusterings by different methods and quantify their quality
  }
  \item{ \code{\link{consensus}} }{
    combine partitions of several methods and dissimilarities to a joint one.
  }
  \item{ \code{\link{predstride}} }{
    compare the gain by each further partition with that of random data
  }
  \item{ \code{\link{predstrength}} }{
    test if partitions are found again in the other half of the plots
  }
  \item{ \code{\link{predregion}} }{
    test if partitions are found again in other regions
  }
  \item{ \code{\link{predspecies}} }{
    test how well partitions predict species that were not used to find them
  }
  \item{ \code{\link{stride}} }{
    number of faithful species for each partition
  }
  \item{ \code{\link{threshold}} }{
    threshold values set for the Fisher test
  }
  \item{ \code{\link{optimclass1}, \link{optimclass2}} }{
    matrices with the counts of faithful species
  }
  \item{ \code{\link{peaks}} }{
    local maxima of the counts of faithful species along the stride
  }
  \item{ \code{\link{which.max}} }{
    number of partitions with the highest number of faithful species
  }
 }

}

\section{ Properties of Vegsoup* objects }{

As outlined above, a \verb{Vegsoup} object contains several data partitions.
Besides the species and sites data it contains a taxonomic reference for all
taxa, a definition of a cover scale, the standardization and the dissimilarity
measure to apply, and spatial coordinates. Basic parameters of existing
\verb{Vegsoup} objects can be obtained, and in most cases also changed, by:

 \describe{
  \item{ \code{\link{decostand}} }{
    retrieve or set a standardization method
  }
  \item{ \code{\link{vegtrans}} }{
    retrieve or set a transformation of cover values, also \code{sqrt(x)}
  }
  \item{ \code{\link{vegdist}} }{
    retrieve or set a dissimilarity measure
  }
  \item{ \code{\link{nrow}, \link{ncol}, \link{dim}} }{
    return the dimensions of the species matrix
  }
  \item{ \code{\link{ncell}, \link{fill}} }{
    report the number of cells and the percentage of non zero elements in the
    species matrix
  }
  \item{ \code{\link{coverscale}} }{
    get or set the cover scale
  }
  \item{ \code{\link{BraunBlanquetReduce}} }{
    reduce the 9 point Braun-Blanquet scale to the 7 point scale
  }
  \item{ \code{\link{crosswalk}} }{
    corresponding codes of two cover scales
  }
  \item{ \code{\link{layers}} }{
    the unique layers/strata
  }
  \item{ \code{\link{coordinates}} }{
    get or set the coordinates of plots
  }
  \item{ \code{\link{ext}, \link{bbox}} }{
    spatial extent
  }
  \item{ \code{\link{proj4string}} }{
    projection attributes (coordinate reference system)
  }
 }

For \verb{VegsoupPartition} objects the following additional methods are
defined.

 \describe{
  \item{ \code{\link{partitioning}} }{
    partitioning vector
  }
  \item{ \code{\link{getK}} }{
    number of partitions
  }
  \item{ \code{\link{partitions}} }{
    number of plots in each partition
  }
 }

}

\section{ Summarizing and validation }{

 \describe{
  \item{ \code{\link{summary}} }{
    show summary, this is also the default if an object is printed
  }
  \item{ \code{\link{head}, \link{tail}} }{
    return the first or last parts of the species matrix
  }
  \item{ \code{\link{richness}} }{
    dataset, sample or pooled species richness
  }
  \item{ \code{\link{abundant}} }{
    species with high constancy and their typical cover
  }
  \item{ \code{\link{outlier}} }{
    outliers based on mean inter-plot dissimilarity or nearest neighbour criterion
  }
  \item{ \code{\link{nndist}} }{
    nearest neighbours in the dissimilarity matrix
  }
  \item{ \code{\link{distconnected}} }{
    test if dissimilarities are connected
  }
 }

For \verb{VegsoupPartition} objects the following additional methods are
defined.

 \describe{
  \item{ \code{\link{spread}} }{
    list all occurrences of species in partitions
  }
  \item{ \code{\link{private}} }{
    species that occur in a single partition only
  }
  \item{ \code{\link{shared}} }{
    matrix showing percentages of shared species between partitions
  }
  \item{ \code{\link{typical}} }{
    identify plots that typify partitions
  }
  \item{ \code{\link{silhouette}} }{
    evaluate partitions by silhouette information
  }
  \item{ \code{\link{partana}} }{
    evaluate partitions by partition analysis
  }
  \item{ \code{\link{disdiam}} }{
    evaluate partitions by dissimilarity diameters
  }
  \item{ \code{\link{tabdev}} }{
    evaluate partitions by table deviance and calculate the probability of
    observing as low a deviance as observed
  }
  \item{ \code{\link{murdoch}} }{
    indicator value for species preference
  }
  \item{ \code{\link{stable}} }{
    stability of a partitioning under resampling
  }
  \item{ \code{\link{singletons}, \link{singleton}} }{
    test for, or identify, partitions with only a single plot
  }
 }

}

\section{ Indicator species analysis }{

 \describe{
  \item{ \code{\link{fidelity}} }{
    a large set of indices to quantify the fidelity of species to partitions
  }
  \item{ \code{\link{FisherTest}, \link{Phi}, \link{Indval}} }{
    matrices of a single index, Fisher's exact test, the phi coefficient or
    the indicator value by Dufrene and Legendre
  }
  \item{ \code{\link{SigFidelity}} }{
    permutation test for the association of species and groups
  }
  \item{ \code{\link{differential}} }{
    differential species according to Tsiripidis et al. (2009)
  }
  \item{ \code{\link{tdv}} }{
    differential value of species and total differential value
  }
  \item{ \code{\link{isamic}} }{
    indicator species analysis minimizing intermediate constancies
  }
  \item{ \code{\link{compspec}} }{
    compositional specificity of species
  }
  \item{ \code{\link{Indpower}} }{
    indicator power of species
  }
 }

}

\section{ The species matrix stored in Vegsoup objects }{
Several methods retrieve a community table as class \verb{matrix} from
\verb{Vegsoup} objects. All methods access \emph{slot 'species'} of an object.
Transposed versions of each are available with argument \code{mode = "R"}.

 \describe{
  \item{ \code{\link{as.logical}} }{
    returns a \verb{matrix} with zeros coding for absences and ones for
    presences
  }
  \item{ \code{\link{as.numeric}} }{
    returns a \verb{matrix} with species abundances decoded by a coverscale,
    usually percentage cover
  }
  \item{ \code{\link{as.character}} }{
    returns a \verb{matrix} with species abundances in the data set's original
    scale
  }
  \item{ \code{\link{as.matrix}} }{
    equivalent to the above, but storage type controlled by argument \code{typeof}
  }
  \item{ \code{\link{as.array}} }{
    three dimensional array, the third dimension represents the layers
  }
  \item{ \code{\link{as.vector}} }{
    returns a vector with storage mode controlled by argument \code{mode}
  }
  \item{ \code{\link{indices}} }{
    pointer to non empty cells in the species matrix
  }
  \item{ \code{\link{rowSums}, \link{colSums}} }{
    row and column sums of the species matrix (presence/absence)
  }
  \item{ \code{\link{rowMeans}, \link{colMeans}} }{
    row and column means of the species matrix (cover)
  }
  \item{ \code{\link{as.dist}} }{
    compute a dissimilarity matrix
  }
  \item{ \code{\link{as.hclust}, \link{as.dendrogram}} }{
    dendrogram of partitions
  }
  \item{ \code{\link{as.data.frame}} }{
    species and sites data in long format
  }
  \item{ \code{\link{quantile}} }{
    sample quantiles of cover for each species, by partitions if there are any
  }
 }

}

\section{ Row and Column Names }{

Vegsoup objects have row and column names. Row names are the plots
(\enc{relevés}{releves}). Row names are shared among the species matrix and the
sites data frame. Column names are either dimnames of the species matrix (class
\code{matrix}) or the names of the sites data (\code{colnames} relates to the
species matrix, whereas \code{names} relates to the sites data). The \verb{$}
operator acts as for data frames, it extracts a column of the sites data.
Replacement methods are also defined.

 \describe{
  \item{ \code{\link{rownames}, \link{row.names}} }{
    plot names (mode \verb{character}), the identifier of the sampling units
  }
  \item{ \code{\link{colnames}} }{
    compound string of abbreviated scientific species names and layer
    (collapsed with \verb{@})
  }
  \item{ \code{\link{dimnames}} }{
    \code{dimnames(as.matrix(x))} equaling rownames and colnames as above
  }
  \item{ \code{\link{names}} }{
    column names of the sites data
  }
 }

}

\section{ Listing species and plots }{

 \describe{
  \item{ \code{\link{relevee}} }{
    list a single \enc{relevé}{releve}
  }
  \item{ \code{\link{taxon}} }{
    scientific names, optionally only those that match a pattern
  }
  \item{ \code{\link{taxalist}} }{
    list of taxon names
  }
  \item{ \code{\link{abbr}} }{
    abbreviations (abbr) used to encode scientific species names
  }
 }

}

\section{ Manipulating Vegsoup objects }{

 \describe{
  \item{ \code{\link{bind}} }{
    combine a sequence of objects and bind to a single object
  }
  \item{ \code{\link{Extract}} }{
    basic row and column-wise indexing
  }
  \item{ \code{\link{subset}} }{
    subset based on literal taxon names
  }
  \item{ \code{\link{combine}} }{
    combines two or more taxa by selecting scientific species names
  }
  \item{ \code{\link{uncombine}} }{
    restores combined taxa, \code{\link{combined}} lists them
  }
  \item{ \code{\link{compress}} }{
    reduce sites and taxonomy to a minimum
  }
  \item{ \code{\link{layers}} }{
    combine layers or, by its replacement method, change the order of layers
  }
  \item{ \code{\link{intersect}} }{
    plot names or species two objects have in common
  }
 }

For \verb{VegsoupPartition} objects the following additional methods are
defined.

 \describe{
  \item{ \code{\link{partition}} }{
    extract parts (partitions) of an object
  }
  \item{ \code{\link{reorder}} }{
    renumber partitions according to the topology of a dendrogram
  }
  \item{ \code{\link{isolate}} }{
    move selected plots to a new partition
  }
  \item{ \code{\link{seriation}} }{
    modify an object's internal order as to reflect a vegetation table
  }
 }

}

\section{ Sampling }{

\verb{Vegsoup*} objects can be (sub)sampled with the following methods.

 \describe{
  \item{ \code{\link{sample}} }{
    random samples and permutations
  }
  \item{ \code{\link{hcr}} }{
    heterogeneity-constrained random samples
  }
 }

}

\section{ Table methods }{

Only class \verb{VegsoupPartition} has meaningful table methods, although some
work for unpartitioned objects as well (constancy and contingency).

 \describe{
  \item{ \code{\link{constancy}} }{
     constancy table
  }
  \item{ \code{\link{contingency}} }{
     contingency table
  }
  \item{ \code{\link{average}} }{
     table of mean abundances in partitions
  }
  \item{ \code{\link{confusion}, \link{accuracy}, \link{rand}} }{
     compare two partitionings of the same data set
  }
  \item{ \code{\link[=predict.VegsoupPartition]{predict}} }{
     assign new plots to existing partitions
  }
  \item{ \code{\link{as.table}} }{
     tabulate partitions against a variable of the sites data
  }
  \item{ \code{\link{partitionNames}} }{
    names of partitions
  }
  \item{ \code{\link{partitioningMatrix}} }{
     memberships of plots to partitions
  }
  \item{ \code{\link{partitioningCombinations}} }{
     tabulate all possible combinations of partitions
  }
 }

}

\section{ Optimization }{

The partitioning vector of \verb{VegsoupPartition} objects can be optimized
with the following methods.

 \describe{
  \item{ \code{\link{optsil}} }{
    modify partitioning as to optimize silhouette widths
  }
  \item{ \code{\link{remos}} }{
    as above but with the REMOS algorithm
  }
  \item{ \code{\link{optindval}} }{
    modify partitioning as to optimize Dufrene and Legendre's indicator value
  }
  \item{ \code{\link{opttdv}} }{
    modify partitioning as to optimize the total differential value
  }
  \item{ \code{\link{optpred}} }{
    modify partitioning as to optimize the prediction of species lists
  }
 }

}

\section{ Spatial methods }{

 \describe{
  \item{ \code{\link{spTransform}, \link{project}} }{
   map projection and datum transformation of plot locations
  }
  \item{ \code{\link{as.sf}} }{
   sites data with geometry as class \code{"sf"} (package \pkg{sf})
  }
  \item{ \code{\link{vect}} }{
   as above but as class \code{"SpatVector"} (package \pkg{terra})
  }
  \item{ \code{\link{SpatialPointsVegsoup}} }{
   as above but as class \code{"SpatialPointsDataFrame"} (package \pkg{sp})
  }
  \item{ \code{\link{updateVegsoup}} }{
   convert objects created before version 0.3-0
  }
  \item{ \code{\link{over}} }{
   overlay method for spatial polygons
  }
  \item{ \code{\link{extract}} }{
   extract the values of a \verb{SpatRaster} object (package \pkg{terra})
  }
  \item{ \code{\link{elevation}} }{
   elevation of plots from web services
  }
 }

}

\section{ Plotting }{

 \describe{
  \item{ \code{\link[vegsoup:plot-methods]{plot}} }{
    diagnostic plots
  }
  \item{ \code{\link{hist}} }{
    histogram of species occurrences, richness or fidelity values
  }
  \item{ \code{\link{quicklook}} }{
    open an interactive map of plot locations
  }
  \item{ \code{\link{ellipsoidhull}} }{
    add ellipsoid hulls of partitions to a map
  }
  \item{ \code{\link{rectangles}} }{
    plot a box according to the number of species and plots of each partition
  }
  \item{ \code{\link{plotPCO}} }{
    plot principal coordinates
  }
  \item{ \code{\link{coldiss}} }{
    plot the unordered and ordered matrix of dissimilarities
  }
 }

}

\section{ Writing files }{

 \describe{
  \item{ \code{\link{write.verbatim}} }{
    plain text table for mono-spaced fonts
  }
  \item{ \code{\link{Latex}} }{
    synoptic vegetation tables and listings of species and sites to be compiled
    with LaTeX. The \pkg{synoptic} package
    (\url{https://github.com/kardinal-eros/synoptic}) provides another
    implementation.
  }
  \item{ \code{\link{KML}} }{
    visualization in Google Earth
  }
 }

}

\section{ Miscellaneous }{

 \describe{
  \item{ \code{\link{compass}} }{
    cut numeric values of angular degrees into the points of the compass rose
  }
  \item{ \code{\link{tile2latlng}}, \code{\link{str2latlng}} }{
    conversion of coordinates
  }
 }

}

\author{
Maintainer: Roland Kaiser \email{kardinal.eros@gmail.com}
}

\seealso{
\code{\linkS4class{Vegsoup}},
\code{\linkS4class{VegsoupPartition}},
\code{\linkS4class{VegsoupPartitionFidelity}},
\code{\linkS4class{VegsoupOptimstride}}

Packages \code{\link[vegan:vegan-package]{vegan}}, \pkg{labdsv},
\code{\link[vegdata:vegdata-package]{vegdata}} and
\code{\link[mefa:mefa-package]{mefa}}
}

\examples{
require(vegsoup)

# a data set of alpine vegetation
data(windsfeld)
x <- windsfeld
x

# properties of the object
dim(x)
layers(x)
coverscale(x)@name
names(x)

# use presence/absence of species and Bray-Curtis dissimilarity
decostand(x) <- "pa"
vegdist(x) <- "bray"

# classification
x <- VegsoupPartition(x, k = 3, method = "ward")
partitions(x)

# species with the highest fidelity to each partition
f <- fidelity(x, method = "IndVal.g", verbose = FALSE)
m <- getStat(f)
apply(m, 2, function (x) names(head(sort(x, decreasing = TRUE), 3)))

# constancy table (\%)
head(constancy(x))

# altitude of plots in partitions
tapply(x$altitude, partitioning(x), median)
}

\keyword{ package }
\keyword{ multivariate }
\keyword{ manip }
\keyword{ spatial }

