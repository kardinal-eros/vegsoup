\encoding{UTF-8}

\name{twinspan}

\alias{twinspan}
\alias{print.twinspanVegsoup}
\alias{summary.twinspanVegsoup}
\alias{cut.twinspanVegsoup}
\alias{as.hclust.twinspanVegsoup}
\alias{plot.twinspanVegsoup}

\title{ Two-way indicator species analysis (TWINSPAN) }

\description{
Divide plots, and subsequently species, repeatedly into two groups by means of
correspondence analysis (Hill 1979). To get a partition with a given number of
groups use \code{\link{VegsoupPartition}} with \code{method = "twinspan"}, the
modified TWINSPAN of \enc{Roleček}{Rolecek} et al. (2009).
}

\usage{
twinspan(x, cutlevels = c(0, 2, 5, 10, 20), groupmin = 5, levmax = 6,
         indmax = 7)

\method{summary}{twinspanVegsoup}(object, what = c("quadrat", "species"),
        level = object$levelmax, ...)

\method{cut}{twinspanVegsoup}(x, level = x$levelmax, what = c("quadrat", "species"), ...)

\method{as.hclust}{twinspanVegsoup}(x, height = c("level", "heterogeneity"), ...)

\method{plot}{twinspanVegsoup}(x, height = c("level", "heterogeneity"),
     main = "TWINSPAN", xlab = "", sub = "", ylab, ...)
}

\arguments{
  \item{ x, object }{
    \verb{Vegsoup*} object for \code{twinspan}, otherwise its result.
  }
  \item{ cutlevels }{
    cut levels of pseudospecies, up to nine increasing numbers in units of
    cover, usually percent. Use \code{0} for presence/absence.
  }
  \item{ groupmin }{
    groups with less plots (or species) are not divided.
  }
  \item{ levmax }{
    number of levels of the hierarchy, not more than 15. High values need much
    memory.
  }
  \item{ indmax }{
    maximum number of indicator species for a division, not more than 15.
  }
  \item{ what }{
    groups of plots (\code{"quadrat"}) or species.
  }
  \item{ level }{
    level of the hierarchy, the first division gives level 1.
  }
  \item{ height }{
    height of divisions in the tree, either the level of the hierarchy or the
    heterogeneity (total inertia) of the group that is divided.
  }
  \item{ main, xlab, sub, ylab }{
    titles of the plot.
  }
  \item{ \dots }{
    further arguments for \code{\link{plot.hclust}}, otherwise not used.
  }
}

\details{
Cover values are taken from the object regardless of \code{\link{decostand}} and
\code{\link{vegtrans}}, because cut levels already define a transformation. A
pseudospecies is the occurrence of a species with at least the cover of a cut
level. For ordinal cover scales these are the percentages of the scale, see
\code{\link{coverscale}}. Species in different layers are different species.

Groups have the numbers of TWINSPAN: 1 are all plots, group \eqn{i} is divided
into groups \eqn{2i} (negative) and \eqn{2i + 1} (positive).

\code{summary} prints divisions with their eigenvalue, the indicator
pseudospecies (sign, species and number of the cut level) and the lowest
indicator score of the positive group.

\code{cut} returns the groups at a level of the hierarchy. The result can be used
as argument \code{clustering} of \code{\link{VegsoupPartition}}, this is the
classic TWINSPAN. It allows only numbers of groups that belong to a level.

The modified TWINSPAN, \code{VegsoupPartition(x, k, method = "twinspan")}, always
divides the most heterogeneous group next, until there are \code{k} groups. The
divisions are the same. In \code{plot(x, height = "heterogeneity")} the
divisions are arranged accordingly. If a group is more heterogeneous than the one
it is part of, both are drawn at the same height.
}

\value{
\code{twinspan} returns an object of class \code{"twinspanVegsoup"} and
\code{"twinspan"}, a list with the same structure as that of package
\pkg{twinspan} (\url{https://github.com/jarioksa/twinspan}). If that package is
installed further functions are available, for example
\code{twinspan::twintable}.

\code{cut} returns a named vector and \code{as.hclust} an object of class
\code{"\link{hclust}"}, its leaves are the final groups of plots.
}

\note{
Groups are the same as those of package \pkg{twinspan}. The order of species may
be reversed.
}

\references{
  Hill, M.O. (1979). TWINSPAN - a FORTRAN program for arranging multivariate data
  in an ordered two-way table by classification of the individuals and
  attributes. Cornell University, Ithaca, New York.

  \enc{Roleček}{Rolecek}, J., \enc{Tichý}{Tichy}, L., \enc{Zelený}{Zeleny}, D. and
  \enc{Chytrý}{Chytry}, M. (2009). Modified TWINSPAN classification in which the
  hierarchy respects cluster heterogeneity. Journal of Vegetation Science,
  20:596-602. \doi{10.1111/j.1654-1103.2009.01062.x}.
}

\author{
Mark O. Hill wrote the Fortran code, Jari Oksanen turned it into the package
\pkg{twinspan}, from which it was taken. Roland Kaiser
}

\seealso{
  \code{\link{VegsoupPartition}}, \code{\link{OptimStride}}
}

\examples{
data(windsfeld)

x <- twinspan(windsfeld)
x
summary(x, level = 2)
plot(x, height = "heterogeneity")

# classic TWINSPAN, groups of the second level
x1 <- VegsoupPartition(windsfeld, clustering = cut(x, level = 2))
partitions(x1)

# modified TWINSPAN with five groups
x2 <- VegsoupPartition(windsfeld, k = 5, method = "twinspan")
table(partitioning(x1), partitioning(x2))

# arrange species in the order of TWINSPAN
x$species$labels[x$species$index][1:10]
}

\keyword{ multivariate }
\keyword{ cluster }
