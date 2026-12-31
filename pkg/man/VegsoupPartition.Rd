\encoding{UTF-8}

\name{VegsoupPartition}

\alias{VegsoupPartition}

\title{ Partition a Vegsoup object }

\description{
Create an object of class \code{'VegsoupPartition'} by selecting a predefined
clustering algorithm, an existing grouping or a function.
}

\usage{
VegsoupPartition(obj, k, method = c("flexible", "ward", "pam", "kmeans",
                 "optpart", "wards", "fanny", "FCM", "KM", "twinspan",
                 "external"),
                 clustering, polish = FALSE, seed = NULL, verbose = FALSE,
                 alpha = 0, range = Inf, ...)
}

\arguments{
  \item{ obj }{
    \verb{Vegsoup*} object.
  }
  \item{ k }{
    number of partitions to create. If it is 1, this is also the default if
    argument \code{clustering} is missing as well, the whole object forms a
    single partition. For objects of class
    \code{\linkS4class{VegsoupOptimstride}} the default is the number of
    partitions with the highest number of faithful species. It is not needed
    with argument \code{clustering}.
  }
  \item{ method }{
    clustering method, either one of the given names or a function. The default
    is \code{"flexible"}. See \sQuote{Details}.
  }
  \item{ clustering }{
    an existing grouping, either a vector with one element for each plot or the
    name of a column in the sites data. See \code{\link{names}}.
  }
  \item{ polish }{
    apply optimization of silhouette widths \code{\link{optsil}} to merge
    singletons into an existing multi element partition. Note, this will likely
    decrease the initial number of \code{k}!
  }
  \item{ seed }{
    set the random number generator to make results of methods with random
    starts, e.g. \code{"kmeans"}, \code{"FCM"} and \code{"KM"}, reproducible.
  }
  \item{ verbose }{
    print diagnostic messages.
  }
  \item{ alpha }{
    the share of location in the dissimilarities, a number between 0 (only
    species) and 1 (only location). See \sQuote{Details}.
  }
  \item{ range }{
    distance in km at which geographic distances level off, by default they do
    not. Only used if \code{alpha} is not 0.
  }
  \item{ \dots }{
    the fuzziness exponent, that is \code{memb.exp} for method \code{"fanny"}
    and \code{m} for method \code{"FCM"}, and arguments \code{cutlevels},
    \code{groupmin} and \code{heterogeneity} for method \code{"twinspan"},
    otherwise not used.
  }
}

\details{
The function creates a partitioned object of class \code{'Vegsoup'} using
several clustering methods. All methods except \code{"kmeans"} and
\code{"twinspan"} take a
\code{'dist'} object as data argument, \code{\link{as.dist}(obj)}. Therefore the
standardization and the dissimilarity measure set for the object
(\code{\link{decostand}} and \code{\link{vegdist}}) determine the result. If
nothing was set these are untransformed cover values and Bray-Curtis
dissimilarities (\code{"bray"}).
Untransformed cover is often not a good choice, see
\sQuote{Cover or presence/absence}.
\code{"kmeans"} uses the data matrix (\code{as.matrix(obj)}). Specific
implementation details are given below:

  \describe{
    \item{ ward }{
    calls \code{cluster::agnes} with \code{method = "ward"}. This is
    Ward's criterion applied to the dissimilarities as they are, the same as
    \code{stats::hclust} with \code{method = "ward.D2"} (Murtagh and Legendre
    2014). See also \code{wards}.
    }
    \item{ flexible }{
    calls \code{cluster::agnes} with \code{method = "flexible"} and
    \code{par.method = c(alpha, alpha, beta, 0)}, where \code{alpha = 0.625} and
    \code{beta = 1 - 2 * alpha}.
    }
    \item{ pam }{
    calls \code{cluster::pam} with no specific additional options, except
    argument \code{k}.
    }
    \item{ optpart }{
    starts with the partitioning of method \code{"flexible"} and moves plots
    between partitions as to optimize the ratio of within-cluster to
    among-cluster similarity (see \code{\link{partana}}). The number of
    partitions may decrease.
    }
    \item{ kmeans }{
    calls \code{stats::kmeans} with \code{centers = k}. It doesn't use a
    dissimilarity matrix and proper standardization is required (e.g.
    Hellinger-distances, \code{decostand(obj) <- "hellinger"} and
    \code{vegdist(obj) <- "euclidean"}). In most cases method \code{"KM"} is
    preferred.
    }
    \item{ wards }{
    calls \code{stats::hclust} with \code{method = "ward.D"}. This is
    the same as \code{method = "ward.D2"} (or method \code{"ward"}) applied to the
    square roots of the dissimilarities, only the heights of the dendrogram are
    squared. It is the appropriate variant for Bray-Curtis dissimilarities.
    Their square roots are Euclidean distances, as Ward's criterion assumes, but
    the dissimilarities themselves in general are not. Results of equivalent
    variants may differ if dissimilarities are tied.
    The Ward clusterings mentioned in \sQuote{Cover or presence/absence} were
    obtained in this way.
    }
    \item{ fanny }{
    calls \code{cluster::fanny} with \code{k = k}, argument \code{memb.exp} is
    set to \code{1.1} if not supplied.
    }
    \item{ FCM, KM }{
    calls \code{vegclust::vegclustdist} with \code{mobileMemb = k} and
    \code{method = "FCM"}, respectively \code{"KM"}. Argument \code{m} is set to
    \code{1.1} if not supplied. If you need further arguments use the function
    interface (see below).
    }
    \item{ twinspan }{
    the modified TWINSPAN of \enc{Roleček}{Rolecek} et al. (2009). The most
    heterogeneous group is divided by TWINSPAN until there are \code{k} groups.
    It uses cover values, neither standardization nor transformation count.
    Pseudospecies are defined by \code{cutlevels = c(0, 2, 5, 10, 20)}, and
    groups with less than \code{groupmin = 5} plots are not divided. If therefore
    \code{k} is not reached there is a warning. The heterogeneity of a group is
    either its total inertia in a correspondence analysis of pseudospecies
    (\code{heterogeneity = "inertia"}, the default), Whittaker's beta diversity
    (\code{"whittaker"}), or the mean of dissimilarities as defined by
    \code{\link{vegdist}(obj)} (\code{"dissimilarity"}). See
    \code{\link{twinspan}} for indicator species, a tree, and the classic method.
    }
    \item{ external }{
    takes the grouping supplied with argument \code{clustering}, there is no
    need to specify the method. If \code{clustering} is of length 1, it is the
    name of a column in the sites data. The values are coerced by
    \code{as.numeric(factor(clustering))}, partitions are therefore numbered in
    the order of the sorted unique values, or of the levels of a factor. The
    values are kept as names of partitions, see \code{\link{partitionNames}}. This
    does not apply to numeric vectors. Use \code{verbose = TRUE} to print the
    assignment.
    }
    \item{ a function }{
    The function is called with three arguments, the dissimilarity matrix
    \code{Xd}, the (possibly standardized) species matrix \code{X}, and the
    number of partitions \code{k}. It has to accept all of them, e.g.
    \code{function (Xd, X, k)} or \code{function (Xd, k, ...)}, and must return
    nothing but a vector of integers in the order of plots. Names are assigned
    automatically. If the result does not cover all plots it needs names, plots
    without an assignment are dropped with a warning.
    }
  }

Depending on the applied method the partitioning vector is obtained as follows:
\code{'agnes'} and \code{'hclust'} objects are sliced by subsequent calls to
\code{\link{cutree}} to obtain \emph{k} partitions. Objects of class
\code{'pam'}, \code{'fanny'} and \code{'kmeans'} already contain a cluster(ing)
attribute. Fuzzy clusterings of package \pkg{vegclust} are converted with
\code{vegclust::defuzzify}.

If \code{polish} is \code{TRUE} the function tries to groom singletons
(partitions with a single plot) using the \code{\link{optsil}} procedure. This
may take some time to complete. Argument \code{maxitr} is set to \code{k^2}.

If \code{alpha} is greater than 0 the location of plots counts too. The
dissimilarities \eqn{d} are replaced by \eqn{\sqrt{(1 - \alpha) d^2 + \alpha g^2}}{sqrt((1 - alpha) * d^2 + alpha * g^2)},
where \eqn{g} are geographic distances, both divided by their maximum. For
method \code{"ward"} this follows the idea of Chavent et al. (2018). If
\code{range} is given, \eqn{g} is \eqn{1 - \exp(-km / range)}{1 - exp(-km / range)},
so that it makes little difference if plots are far or very far apart. All plots
need coordinates. Methods \code{"kmeans"}, \code{"twinspan"} and \code{"external"} do
not use dissimilarities and give an error. Functions such as
\code{\link{silhouette}} still refer to the dissimilarities of species. Values
of \code{alpha} above about 0.25 easily replace types of vegetation by regions.
Compare the result with that of \code{alpha = 0}, and see argument \code{weight}
of \code{\link{optpred}} for another way to include location.
}

\section{Cover or presence/absence}{
  The default, untransformed cover values and Bray-Curtis dissimilarities, is
  not a recommendation. Untransformed cover gives most weight to a few dominant
  species. In a comparison of 35 data sets,
  mostly from the Eastern Alps, plots were classified by a random half of the
  species, and the partitions were judged by how well they predict the other
  half. Partitions based on untransformed cover did worst (adjusted
  \eqn{R^2}{R2} of method \code{"flexible"} 0.227 compared with 0.292 for
  presence/absence, and of Ward clustering 0.228 compared with 0.296, or 0.298
  for cover raised to the power of 0.25). Unless dominance is meant to define the
  partitions, use presence/absence, \code{decostand(obj) <- "pa"}, or strongly
  reduced cover, \code{vegtrans(obj) <- "^0.25"} (see \code{\link{vegtrans}}).

  This refers to the prediction of species only, which is one property of a
  classification among others. It does not show that presence/absence is
  preferable in general. Use \code{\link{predspecies}} to compare settings with
  your own data.
}

\section{Warning}{
  Higher values of \code{memb.exp} may cause method \code{"fanny"} to warn that
  all memberships are close to \code{1/k}. In this case the partitioning is not
  informative. The default of 1.1 avoids this in most cases.
}

\value{
  Returns an object of class \code{\linkS4class{VegsoupPartition}}. For method
  \code{"fanny"} the memberships are added to the sites data as columns
  \code{M1} to \code{Mk}.
}

\references{
  Chavent, M., Kuentz-Simonet, V., Labenne, A. and Saracco, J. (2018). ClustGeo:
  an R package for hierarchical clustering with spatial constraints.
  Computational Statistics, 33:1799-1822. \doi{10.1007/s00180-018-0791-1}.

  De \enc{Cáceres}{Caceres}, M., Font, X. and Oliva, F. (2010). The management of
  vegetation classifications with fuzzy clustering. Journal of Vegetation
  Science, 21:1138-1151.

  Kaufman, L. and Rousseeuw, P.J. (1990). Finding Groups in Data: An
  Introduction to Cluster Analysis. Wiley, New York.

  Lance, G.N. and Williams, W.T. (1967). A general theory of classificatory
  sorting strategies, I. Hierarchical systems. The Computer Journal, 9:373-380.

  Murtagh, F. and Legendre, P. (2014). Ward's hierarchical agglomerative
  clustering method: which algorithms implement Ward's criterion? Journal of
  Classification, 31:274-295. \doi{10.1007/s00357-014-9161-z}.

  Roberts, D.W. (2015). Vegetation classification by two new iterative
  reallocation optimization algorithms. Plant Ecology, 216:741-758.

  \enc{Roleček}{Rolecek}, J., \enc{Tichý}{Tichy}, L., \enc{Zelený}{Zeleny}, D. and
  \enc{Chytrý}{Chytry}, M. (2009). Modified TWINSPAN classification in which the
  hierarchy respects cluster heterogeneity. Journal of Vegetation Science,
  20:596-602. \doi{10.1111/j.1654-1103.2009.01062.x}.

  Ward, J.H. (1963). Hierarchical grouping to optimize an objective function.
  Journal of the American Statistical Association, 58:236-244.
}

\author{ Roland Kaiser }

\seealso{
  \code{\linkS4class{VegsoupPartition}},
  \code{\link{partitioning}},
  \code{\link{OptimStride}}, \code{\link{predstride}}, \code{\link{predstrength}}, \code{\link{predregion}}, \code{\link{consensus}} to find a number of
  partitions, \code{\link{predspecies}} to compare methods and settings,
  \code{\link{optsil}}, \code{\link{remos}}, \code{\link{opttdv}},
  \code{\link{optpred}} to optimize an existing partitioning,
  \code{\link{agnes}}, \code{\link{hclust}}, \code{\link{twinspan}}
}

\examples{
require(vegsoup)

data(windsfeld)
x <- windsfeld
decostand(x) <- "pa"
vegdist(x) <- "bray"

# predefined methods
x1 <- VegsoupPartition(x, k = 3, method = "ward")
x2 <- VegsoupPartition(x, k = 3, method = "pam")
table(partitioning(x1), partitioning(x2))

# an existing grouping, a column of the sites data
x3 <- VegsoupPartition(x, clustering = "alliance", verbose = TRUE)
partitions(x3)
partitionNames(x3)

# the same with a vector
x4 <- VegsoupPartition(x, clustering = x$alliance)
all(partitioning(x3) == partitioning(x4))

# species and location of plots
x7 <- VegsoupPartition(x, k = 3, method = "ward", alpha = 0.2)
rand(x1, x7)

# any other method, e.g. average linkage
upgma <- function (Xd, k, ...) {
	cutree(hclust(Xd, method = "average"), k)
}
x5 <- VegsoupPartition(x, k = 3, method = upgma)
partitions(x5)

# assign singletons to other partitions
x6 <- VegsoupPartition(x, k = 3, method = upgma, polish = TRUE)
partitions(x6)

# simulate 100 plots and 200 species distributed along a two-dimensional gradient
x <- coenoflex(100, 200)

# use fuzzy clustering
r <- VegsoupPartition(x, k = 2, method = "fanny", memb.exp = 2)
partitioning(r)
head(sites(r))

# plot membership values against gradient values
stars(sites(r)[grep("M", names(r))],
      locations = sites(r)[, grep("gradient", names(r))], len = 0.05,
      draw.segments = TRUE, labels = NULL)
}

\keyword{ multivariate }

