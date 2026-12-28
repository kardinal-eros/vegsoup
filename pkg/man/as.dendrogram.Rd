\encoding{UTF-8}

\name{dendrogram}
\docType{methods}

\alias{as.hclust}
\alias{as.hclust,VegsoupPartition-method}

\alias{as.dendrogram}
\alias{as.dendrogram,VegsoupPartition-method}

\alias{reorder}
\alias{reorder,VegsoupPartition-method}

\title{ Dendrograms of Partitions }

\description{
Compute a hierarchical clustering of the partitions of an object based on a
synoptic table and use it to renumber partitions.
}

\usage{
\S4method{as.hclust}{VegsoupPartition}(x, table = "constancy", ...)

\S4method{as.dendrogram}{VegsoupPartition}(object, table = "constancy", labels = NULL, ...)

\S4method{reorder}{VegsoupPartition}(x, dendrogram, ...)
}

\arguments{
  \item{ x, object }{
    \code{VegsoupPartition} object. 
  }
  \item{ table }{
    character. The table to be used, either \code{"\link{constancy}"},
    \code{"\link{contingency}"} or \code{"\link{average}"}.
  }
  \item{ labels }{
    character. The name of a column in the sites data to label the dendrogram.
    All plots of a partition should have the same value, otherwise the first one
    is used. The default are the numbers of partitions.
  }
  \item{ dendrogram }{
    an object of class \code{"dendrogram"} or one that can be coerced to it,
    e.g. of class \code{"hclust"}.
  }
  \item{ \dots }{
    Arguments passed to \code{\link{hclust}}, e.g. \code{method}.
  }
}

\details{
The dissimilarity of partitions is calculated from the columns of the table with
the measure set for the object, \code{\link{vegdist}(x)}. The defaults of
\code{\link{hclust}} apply, i.e. complete linkage. Plotting the dendrogram
provides insights into the relations of partitions to each other. As the
\code{\link{VegsoupPartition}} constructor function does not retain the hierarchy
of clustering methods, this is a way to rediscover parts of this information.

Method \code{reorder} renumbers partitions, such that they follow the order of
tips in the dendrogram. This is useful to define the order of partitions for
tables, e.g. \code{\link{constancy}} or \code{\link{Latex}}.
}

\value{
\code{as.hclust} returns an object of class \code{\link{hclust}},
\code{as.dendrogram} of class \code{\link{dendrogram}}, and \code{reorder} the
modified \code{VegsoupPartition} object.
}

\author{
   Roland Kaiser
}

\seealso{
\code{\link{VegsoupPartition}}, \code{\link{seriation}}, \code{\link{isolate}}
}

\examples{
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 10)

par(mfrow = c(3,3))

# vegdist defaults to euclidean
vegdist(x)
 
plot(as.hclust(x, "constancy"))
plot(as.hclust(x, "average"))
plot(as.hclust(x, "contingency"))

# resetting invokes recalculation of the partitioning vector!
# we will regenerate it afterwards
p <- partitioning(x)
vegdist(x) <- "bray"
x <- VegsoupPartition(x, method = "external", clustering = p)

plot(as.hclust(x, "constancy"))
plot(as.hclust(x, "average"))
plot(as.hclust(x, "contingency"))

# set method in hclust
plot(as.hclust(x, method = "single"))
plot(as.hclust(x, method = "complete"))
plot(as.hclust(x, method = "average"))

# as.dendrogram
par(mfrow = c(2,1))
plot(as.dendrogram(x))

# define labels for as.dendrogram
x$label <- LETTERS[partitioning(x)]
plot(as.dendrogram(x, labels = "label"))

# renumber partitions according to the dendrogram
labels(as.dendrogram(x))
xx <- reorder(x, as.dendrogram(x))
labels(as.dendrogram(xx))

# see the difference using a constancy table
head(constancy(x))
head(constancy(xx))
}

\keyword{ methods }

