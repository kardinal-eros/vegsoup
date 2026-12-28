\encoding{UTF-8}

\name{coerce}
\docType{methods}

\alias{coerce}
\alias{coerce,Vegsoup,matrix-method}
\alias{coerce,Vegsoup,array-method}
\alias{coerce,Vegsoup,sparseMatrix-method}
\alias{coerce,Vegsoup,dsparseMatrix-method}
\alias{coerce,Vegsoup,dist-method}
\alias{coerce,Vegsoup,list-method}
\alias{coerce,Vegsoup,data.frame-method}
\alias{coerce,Vegsoup,mefa-method}
\alias{coerce,Sites,data.frame-method}
\alias{coerce,Vegsoup,sf-method}
\alias{coerce,Vegsoup,SpatialPoints-method}
\alias{coerce,Vegsoup,SpatVector-method}
\alias{coerce,Vegsoup,SpatialPointsDataFrame-method}
\alias{coerce,coenocline,Vegsoup-method}
\alias{coerce,SpatVector,SpatialPointsDataFrame-method}
\alias{coerce,SpatVector,SpatialPolygonsDataFrame-method}

\title{ Coerce Methods for \sQuote{Vegsoup*} objects  }

\description{
Coerce a \code{'Vegsoup*'} object to another class.
}

\usage{
\S4method{coerce}{Vegsoup,matrix}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,array}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,dist}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,sparseMatrix}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,dsparseMatrix}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,list}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,data.frame}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,mefa}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,sf}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,SpatialPoints}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,SpatVector}(from,to,strict = TRUE)
\S4method{coerce}{Vegsoup,SpatialPointsDataFrame}(from,to,strict = TRUE)
\S4method{coerce}{coenocline,Vegsoup}(from,to,strict = TRUE)
\S4method{coerce}{SpatVector,SpatialPointsDataFrame}(from,to,strict = TRUE)
\S4method{coerce}{SpatVector,SpatialPolygonsDataFrame}(from,to,strict = TRUE)
}

\arguments{
  \item{ from }{
	A \code{Vegsoup*} object, or an object of one of the classes given in \sQuote{Usage}.
  }
  \item{ to }{
	class to coerce to.
  }
  \item{ strict }{
	If TRUE, the returned object must be strictly from the target class.
  }
}

\details{
  The methods are called by \code{as(object, "class")}, see \sQuote{Examples}.
  These are generic coerce methods to ensure that S3 functions dispatch
  properly, especially regarding the \code{as(x, "matrix")} and \code{as(x,
  "dist")} coercion methods. In this way it is almost always possible to
  supply a \code{'Vegsoup*'} object directly to functions for multivariate
  analysis (see \sQuote{Examples}). Note, the matrix coercion retrieves a
  species matrix according to the defaults of \code{\link{as.matrix}} and the
  list coercion calls \code{as.matrix(x, typeof = "character", mode = "Q")}.

  Coercion methods are also provided for spatial vector data, see
  \code{\link{as.sf}} for class \code{"sf"}. Objects of class
  \code{"SpatVector"} (package \pkg{terra}) can be coerced to
  \code{"SpatialPointsDataFrame"} and \code{"SpatialPolygonsDataFrame"}
  (package \pkg{sp}). These methods are intended mainly for backward
  compatibility with legacy workflows relying on \pkg{sp} classes.

  Coercion to sparse matrices is currently rather limited.
}

\value{
  Coercion to \code{'matrix'} and \code{'sparseMatrix'} returns an object of the corresponding class.
  Coercion to \code{'list'} returns a list with three components.
  \item{ species }{
	 object of class \code{'matrix'} and mode \code{"character"}
  }
  \item{ sites }{
	 object of class \code{'data.frame'}
  }
  \item{ taxonomy }{
	object of class \code{\linkS4class{Taxonomy}}
  }

  Coercion to \code{'data.frame'} returns a \code{"data.frame"} with as many rows
  as there are in \code{species(x)}, see \code{\link{as.data.frame}}.

  Coercion to \code{'array'} and \code{'mefa'} (package \pkg{mefa}) returns
  objects of these classes.

  Coercion from \code{"SpatVector"} to spatial classes returns an object of the
  corresponding \pkg{sp} class with geometry and attribute data preserved.
}

\section{ Warning }{
  S3 functions must contain a call to \code{as.matrix} to guarantee dispatch.
  For example \code{metaMDS(obj)} does not work, but other functions in
  package vegan will. Note, if a function that expects a species matrix calls
  \code{as.data.frame} in the function body it will certainly break, because
  the \code{as.data.frame(x)} coercion does not return a species matrix (see
  \code{\link{as.data.frame}})!

  Coercion to class \code{"mefa"} is only meaningful for count data!
}

\author{ Roland Kaiser }

\seealso{
\code{\link{as.matrix}}, \code{\link{as.dist}}, \code{\link{as.data.frame}},
\code{\link{as.sf}}
}

\examples{
require(vegsoup)
require(cluster)

data(barmstein)
x <- barmstein

# same as as.matrix(x, typeof = "numeric")
m <- as(x, "matrix")
dim(m)

# the species matrix as a multi-dimensional array
a <- as(x, "array")
dim(a)

# sparse matrix representation
as(x, "sparseMatrix")

# the data stored in slots 'species', 'sites' and 'taxonomy'
l <- as(x, "list")
sapply(l, class)

# spatial points with the sites data
class(as(x, "sf"))

# automatic dispatch of Vegsoup* object as argument in S3 function
# if they internally call as.matrix or as.dist
decostand(x) <- "hellinger"
vegdist(x) <- "euclidean"

rda(x) # principal component analysis

agnes(x) # agglomerative nesting

# no call to as.dist(d) in hclust, no automatic dispatch
hclust(as.dist(x))
}

\keyword{ methods }

