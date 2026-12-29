\encoding{UTF-8}

\name{bind}

\alias{bind}
\alias{bind,Vegsoup-method}
\alias{bind,VegsoupPartition-method}

\title{ Combine \code{Vegsoup*} objects }

\description{
Take a sequence of arguments of objects from class \code{Vegsoup*} and combine them into a single object.
}

\usage{
\S4method{bind}{Vegsoup}(..., deparse.level = 1)

\S4method{bind}{VegsoupPartition}(..., deparse.level = 1)
}

\arguments{
  \item{ \dots }{
	\verb{Vegsoup*} objects.
  }
  \item{ deparse.level }{
	Not used.
  }
}

\details{
By calling \code{bind} the species, sites, taxonomy and locations of all objects
are combined and a new object is returned. If a list of \code{Vegsoup*} objects
needs to be combined, call \code{do.call("bind", list.of.objects)} (see
\sQuote{Examples}). Sites variables that are not available for all objects are
filled with missing values. Plots are ordered by their names.

If coordinate reference systems differ, coordinates are transformed to the one of
the first object. An error is raised if it is missing for some, but not all
objects. See \code{\link{proj4string}} to assign it.

The dissimilarity measure, the standardization and the transformation (see
\code{\link{vegdist}}, \code{\link{decostand}} and \code{\link{vegtrans}}) are retained if they are the same for all objects.
Otherwise a warning is raised and they are set to the defaults (\code{"bray"} and
none), or, for \code{VegsoupPartition} objects, to the most frequent values
obtained from the input objects.

Partitions of \code{VegsoupPartition} objects are numbered consecutively, those of
the second object follow the ones of the first object, and so on. The method of
the new object is \code{"external"}.

There are also methods for classes \code{\linkS4class{Species}},
\code{\linkS4class{Sites}}, \code{\linkS4class{Taxonomy}} and
\code{\linkS4class{SpeciesTaxonomy}}.
}
\value{
An object of class \code{\linkS4class{Vegsoup}} or
\code{\linkS4class{VegsoupPartition}}.
}

\section{Warning}{
The method raises an error if plot names are not unique after combining objects,
if the cover scales are not the same, or if the same abbreviation is used for
different scientific names. See \code{\link{rownames<-}} to rename plots.
}
\author{
Roland Kaiser
}
\seealso{
\code{\linkS4class{Vegsoup}}, \code{\link{intersect}}, \code{\link{coverscale}}
}
\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# bind Vegsoup objects
# first, split object in three parts
s1 <- x[1:2, ]
s2 <- x[3:4, ]
s3 <- x[5:6, ]

# combine them
xb <- bind(s1, s2, s3)

# equivalent
ss <- list(s3, s1, s2)
xb <- do.call("bind", ss)

# note, ordering is changed
( r0 <- rownames(x) )
( rb <- rownames(xb) )
# restore the original order
rownames(xb[match(r0, rb), ])

# bind VegsoupPartition objects
# first, create 2 partitions (k)
k <- 2
i <- sample(k, nrow(x), replace = TRUE)
# we might have not obtained what we want due to small size
while(length(unique(i)) != k) i <- sample(k, nrow(x), replace = TRUE)

p <- VegsoupPartition(x, clustering = i)

# subset partitions
pp <- sapply(1:k, function (x) partition(p, x))

# bind together again
pp <- do.call("bind", pp)

all(partitioning(p)[rownames(pp)] == partitioning(pp))

# combine different data sets
data(windsfeld)
xy <- bind(barmstein, windsfeld)
xy
table(substring(rownames(xy), 1, 2))
}
\keyword{methods}

