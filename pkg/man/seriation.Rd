\encoding{UTF-8}

\name{seriation}
\docType{methods}

\alias{seriation}
\alias{seriation,Vegsoup-method}
\alias{seriation,VegsoupPartition-method}

\title{ Reorder as to Reflect a Vegetation Table }

\description{
The method rearranges the species matrix according to ordination coordinates, cluster analysis or by species frequencies to achieve a \sQuote{structured} table following phytosociological principles. A modified object is returned as to reflect the order of plots and species as returned by the selected method.
}

\usage{
\S4method{seriation}{Vegsoup}(obj, method, mode, ...)

\S4method{seriation}{VegsoupPartition}(obj, method, mode, ...)
}
\arguments{
  \item{ obj }{
	A \code{Vegsoup*} object.
  }
  \item{ method }{
	Method applied to obtain new order of data set. If missing defaults to
	\code{"dca"}. See \sQuote{Details}.
  }
  \item{ mode }{
	character. If \code{"Q"} only plots are reordered, if \code{"R"} only
	species. Both are reordered if missing.
  }
  \item{ \dots }{
	Arguments passed to \code{\link[vegan:decorana]{decorana}} if
	\code{method = "dca"}.
  }
}
\details{
For objects of class \verb{Vegsoup} the default method \code{"dca"} uses function \code{\link[vegan:decorana]{decorana}} in \pkg{vegan} with default settings, see also \code{\dots}. Method \code{"hclust"} uses \code{\link{hclust}} with argument \code{method = "ward.D"} (Ward's criterion for squared distances), \code{"ward"} calls \code{\link[cluster:agnes]{agnes}} with argument \code{method = "ward"} and \code{"flexible"} invokes \code{agnes} with arguments \code{method = "flexible"} and \code{par.method = c(0.625, 0.625, 1 - 2 * 0.625, 0)}. Finally, method \code{"packed"} simply performs ordering by row and column sums, i.e. the number of species of plots and the number of occurrences of species.

Clustering is based on the dissimilarity measure given by \code{\link{vegdist}(obj)}. Any standardization set by \code{\link{decostand}} applies to all methods except \code{"packed"}. If \code{decorana} fails the order is not changed.

The method defined for class \code{"VegsoupPartition"} equals separate calls to subsets defined by \code{partitioning(obj)}, same as a call to objects of class \verb{Vegsoup}, followed by final combination of all subsets into a single object. Only plots are ordered within each partition by the given \code{method}. They are not ordered if \code{mode = "R"}, or if a partition has less than 3 plots. Partitions are arranged by their numbers, see \code{\link{reorder}} to change them. The order of species is determined by the order they appear in the plots.

Use \code{\link[vegsoup]{Extract}} to reorder plots by explicit indexing.
}
\value{
An object of the same class as \code{obj}.
}
\references{
Hill, M. O. and Gauch, H. G. 1980 Detrended correspondence analysis: an improved ordination technique. \emph{Vegetatio}, \bold{42}, 47--58.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link[vegan:vegemite]{vegemite}} in package \pkg{vegan} for the ancestor of all vegetation table functions,
\code{\link[labdsv:ordcomm]{ordcomm}} for an interactive implementation in package \pkg{labdsv},
and \code{\link{VegsoupPartition}} for creating partitions.
}

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

rownames(seriation(x))
rownames(seriation(x, "packed"))

# only plots, or only species
rownames(seriation(x, mode = "Q"))
head(colnames(seriation(x, mode = "R")))

# use default print method of package Matrix
require(Matrix)
# zero are printed as dots and decimals are truncated to 0
t(as(seriation(x, "dca"), "sparseMatrix"))

# order plots within partitions, by default with method "dca"
data(windsfeld)
y <- seriation(VegsoupPartition(windsfeld, k = 4))
partitioning(y)
rownames(seriation(y, method = "flexible"))
}
\keyword{ methods }

