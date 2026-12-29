\encoding{UTF-8}

\name{layers}
\docType{methods}

\alias{layers}
\alias{layers,Vegsoup-method}

\alias{layers<-}
\alias{layers<-,Vegsoup-method}

\title{ Get or Modify Layers }

\description{
  Modify an object's layer structure by supplying a layer combination vector as
  a character argument \code{collapse}. A layer that is intended to be
  collapsed with one or more layers is simply given the same value of collapse.
  Different aggregation modes are provided.
}

\usage{
\S4method{layers}{Vegsoup}(obj, collapse, aggregate = c("layer", "mean", "min", "max", "sum"),
	   dec = 0, verbose = FALSE)

\S4method{layers}{Vegsoup}(obj) <- value
}

\arguments{
  \item{ obj }{
	\code{Vegsoup*} object.
  }
  \item{ collapse }{
	character. Vector defining a combination of layers, with an element for each
	of \code{layers(obj)}, or a single character to combine all layers. The order
	of strings matters! The current layers are returned if missing and neither
	\code{aggregate} nor other arguments are given.
  }
  \item{ aggregate }{
	character. Layer aggregation mode, one of \code{"layer"}, \code{"mean"},
	\code{"min"}, \code{"max"} or \code{"sum"}. Defaults to \code{"layer"}, see
	\sQuote{Details}.
  }
  \item{ dec }{
	integer. Number of decimals for calculation, defaults to \code{0}. If this
	is not appropriate for \code{coverscale(obj)}, or if the lowest cover value
	would be rounded to zero, the value is increased as necessary.
  }
  \item{ value }{
	character. Permutation of \code{layers(obj)} to reorder layers.
  }
  \item{ verbose }{
	logical. Prints messages.
  }
}

\details{
  A data set composed of more than one layer might be represented as an
  array with three dimensions, plots, species and layers (see
  \code{\link{as.array}}). Unfortunately, many multivariate methods require a
  two-dimensional matrix.

  The design of package vegsoup with regard to layer replication is to encode
  species and layer in a collapsed string which is used then as column names in
  the species matrix. This circumvents the creation of multi-dimensional
  arrays. \code{layers} build blocks in the species matrix. The order is
  determined by \code{layers(obj)}.
  
  For practical reasons, the vegsoup package collapses the species and layer
  dimension into a single string by using the special mark-up character
  \code{'@'}. This concatenation takes place if a species matrix is requested
  from the object, column names are built ad-hoc based on the \verb{Species}
  object stored in \emph{slot 'species'}. The order in which the collapsed
  dimension (layer replicates) appears in the column names of the resulting
  matrix is controlled by the order of \code{layers(obj)}. Permuting this
  order also reorders the blocks of layers.

  The order of layers is from top to bottom when an object is created, combined
  or its layers are collapsed: tree layer (\code{"tl"}), combined woody layers
  (\code{"wl"}), shrub layer (\code{"sl"}), crop layer (\code{"cl"}), herb layer
  (\code{"hl"}), field layer below crops (\code{"fl"}), natant plants
  (\code{"nl"}), submerged plants (\code{"ul"}), moss or cryptogam layer
  (\code{"ml"}), lichen layer (\code{"ll"}) and algal layer (\code{"al"}). Any of these may have a number,
  e.g. \code{"tl0"} for emergent trees above \code{"tl1"}, \code{"tl2"} and
  \code{"tl3"}, or \code{"sl1"} above \code{"sl2"}. The notation of Mucina et al.
  (2000) is also known: \code{"E3"}, \code{"E2"}, \code{"E1"} and \code{"E0"},
  with letters for sublayers. These are \code{"d"} (emergent), \code{"g"}
  (upper or canopy), \code{"b"} (middle or sub-canopy) and \code{"a"} (lower)
  for the Greek letters, e.g. \code{"E3g"}, for aquatic plants \code{"E1e"}
  (emergent), \code{"E1n"} (natant) and \code{"E1s"} (submerged), and
  \code{"E0m"}, \code{"E0l"} and \code{"E0a"} for mosses, lichens and algae. If an object has a layer with another name the order
  is not known. Layers are then ordered as they appear in the data and the first
  one is supposed to be the uppermost.
 
  When aggregating several data sources it might be necessary to
  homogenize the various layers present in the object. For this task some basic
  aggregation modes are provided. Aggregation mode \code{"layer"} combines
  layers assuming their independence (Fischer 2015). For example, a species
  occurring in two layers with a cover of 50 \% will result in an overall cover
  of 75 \%. Mode \code{"sum"} will sum up cover values of all layers
  (see \code{\link[vegdata:tv.veg]{tv.veg}}). If \code{collapse} is missing,
  or of length 1 all layers are collapsed and labeled according to the value of
  \code{collapse}, or \code{0l} if \code{collapse} is missing.
  If \code{collapse} is a character vector it has to match
  \code{length(layers(obj))} (see \sQuote{Examples}).
}

\note{
  The returned object is reordered by plot, abbr and layer!

  If there are any \code{NAs} in \code{collapse} all species that occur only on
  these layers will be dropped from the data set and a warning is issued. This
  can be useful e.g. if you want to drop cryptogams (bryophytes and/or lichens)
  from a dataset that has no complete coverage for these taxa and would
  otherwise influence the analysis (see \sQuote{Examples}).
}
\references{
Mucina, L., Schaminee, J., and Rodwell, J. (2000). Common data standards for recording \enc{relevées}{relevees} in field survey for vegetation classification. Journal of Vegetation Science, 11: 769-772.

Fischer, H. S. (2015). On the combination of species cover values from different vegetation layer. Applied Vegetation Science, 18: 169-170.
}
\value{
A character vector of layers, or an object of the same class as \code{obj} if
layers are combined or reordered.
}

\author{ Roland Kaiser, inspired by code from \emph{Florian Jansen} for function \code{tv.veg} in package \pkg{vegdata}.
}

\examples{
require(vegsoup)

data(windsfeld)
x <- windsfeld

#   print layers
layers(x)

# change order of layers
layers(x) <- rev(layers(x))
layers(x)

# assign wl to sl, tl1 and tl2
# see ?windsfeld for details
x1 <- layers(x, aggregate = "layer",
				collapse = c("ml", "hl", "wl", "wl", "wl"),
				verbose = TRUE)
layers(x1)
# check dimension of data set
# dim(obj)[1] gives number of sites (unique sample plots)
# dim(obj)[2] gives number of species
dim(x1)

# collapse all layers
x2 <- layers(x, aggregate = "layer", collapse = "0l",
				verbose = TRUE)
layers(x2); dim(x2)

# ... another way adopting the default label
x3 <- layers(x, aggregate = "layer",
				verbose = TRUE)
layers(x3); dim(x3)

# drop layer sl as well as tl1 and tl2
x4 <- layers(x, aggregate = "layer",
				collapse = c("ml", "hl", NA, NA, NA),
				verbose = TRUE)
layers(x4)
dim(x4)

# this way we lose most of the plots
x5 <- layers(x, aggregate = "layer",
				collapse = c(NA, NA, NA, "wl", "wl"),
				verbose = TRUE)
layers(x5)
dim(x5)

# subsetting will also extract layers appropriately
layers(x[, grep("@tl", colnames(x))])

# the species<- replacement method provides another means of subsetting
x6 <- x
species(x6) <- species(x)[species(x)$layer == layers(x)[1], ]
layers(x6)
# plots without cryptogams
setdiff(rownames(x), rownames(x6))

# compare aggregation modes for a species occurring in several layers
data(barmstein)
mode <- c("layer", "mean", "min", "max", "sum")
sapply(mode, function (i) {
  as.numeric(layers(barmstein, collapse = "0l", aggregate = i))[, "amel.oval@0l"]
})
}
\seealso{
\code{\link{layer}},
\code{\link{splitAbbr}},
\code{\link{Vegsoup}}
and class \code{\linkS4class{Vegsoup}}
}

\keyword{ methods }
\keyword{ manip }

