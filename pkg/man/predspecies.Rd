\encoding{UTF-8}

\name{predspecies}

\alias{predspecies}
\alias{print.predspecies}
\alias{summary.predspecies}
\alias{print.summary.predspecies}

\title{
Evaluate Partitions by Held-out Species
}
\description{
Classifies plots by a random half of the species and calculates how well the partitions predict the other half. This allows to compare clustering methods, the treatment of cover values, dissimilarities, and the optimization of partitions with species that were not used to find the partitions.
}
\usage{
predspecies(x, k = c(5, 10), method = "flexible", optimize = "none",
            vegtrans = vegsoup::vegtrans(x), decostand = vegsoup::decostand(x),
            vegdist = vegsoup::vegdist(x),
            nitr = 10, seed = NULL, verbose = interactive())

\method{summary}{predspecies}(object, reference = 1, ...)
}
\arguments{
  \item{ x }{
	An object inheriting from class \code{Vegsoup}. An existing partitioning is not used, see \sQuote{Details}.
  }
  \item{ object }{
	A value of \code{predspecies}.
  }
  \item{ k }{
	integer. The numbers of partitions, not only the largest one.
  }
  \item{ method }{
	Methods of \code{\link{VegsoupPartition}}, except for \code{"external"}. A vector of names, a function, or a list of names and functions. Names of the list are used in the result. See \code{\link{VegsoupPartition}} for the arguments of a function.
  }
  \item{ optimize }{
	character. What to do with the partitions found by \code{method}: use them as they are (\code{"none"}), or optimize them with \code{"\link{optsil}"}, \code{"\link{remos}"}, \code{"\link{optpred}"}, \code{optpred} with another criterion (\code{"betabinomial"}, \code{"ml"}, \code{"sc"}, \code{"gkv"}, \code{"gower"}), or \code{"\link{opttdv}"}. All other arguments of these functions have their defaults.
  }
  \item{ vegtrans, decostand, vegdist }{
	Alternatives for the settings of the same name, see \code{\link{vegtrans}}, \code{\link{decostand}} and \code{\link{vegdist}}. The default is the setting of \code{x}. Each element is an alternative, all combinations are used. \code{"none"} (or \code{NULL} in a list) stands for no transformation or standardization. Use a list if several steps make up one alternative, e.g. \code{list("pa", c("max", "total"))}.
  }
  \item{ nitr }{
	integer. The number of random splits of the species.
  }
  \item{ seed }{
	integer. Passed to \code{\link{set.seed}} if given.
  }
  \item{ verbose }{
	logical. Show a progress bar.
  }
  \item{ reference }{
	integer. The combination of setting, method and optimization others are compared with, a row of the table for the first number of partitions.
  }
  \item{ \dots }{
	Not used by the \code{summary} method.
  }
}
\details{
The taxa are divided at random into two halves of equal size. All layers of a taxon belong to the same half. Plots without species in one of the halves are omitted. The first half is used to classify the plots, including standardization, dissimilarities and optimization. The second half, the held-out species, is only used for evaluation. This is repeated \code{nitr} times. All combinations of \code{method}, \code{optimize} and settings are given the same splits, and two calls with the same \code{seed} and \code{nitr} use the same splits as well.

The clustering of square roots of dissimilarities with Ward's method is available as \code{method = "wards"}. It was used in the comparison of 35 data sets mentioned in \code{\link{optpred}}, see also \code{\link{VegsoupPartition}}.

An existing classification can \strong{not} be evaluated in this way if it was made from all species, because no species are left that did not contribute to it. The partitioning of an object of class \code{VegsoupPartition} is therefore not used.

There are two scores, both use presence/absence of the held-out species, and higher values are better.

\code{r2} is the share of dissimilarity that is explained by the partitions, the adjusted distance-based \eqn{R^2}{R2} (see McArdle & Anderson 2001). With \eqn{n} plots, \eqn{k} partitions, and the sums of squared Bray-Curtis dissimilarities in total (\eqn{T}) and within partitions (\eqn{W}), each sum divided by the number of plots it refers to, it is \eqn{1 - \frac{W / (n - k)}{T / (n - 1)}}{1 - (W / (n - k)) / (T / (n - 1))}. It is 0 for a single partition, and about 0 for random ones.

\code{gain} is the gain in log-likelihood in per cent. Each plot is left out in turn and its species are predicted from their frequencies in the other plots of its partition, as in \code{\link{optpred}}. This is compared with a prediction from the frequencies in all other plots. The strength of the shrinkage is estimated from the species used for the classification, not from the held-out ones. The gain is negative if partitions predict worse than no partitions at all.

The scores are related to some of the methods, \code{r2} to those that use dissimilarities, and \code{gain} to \code{optpred}. A difference is more convincing if both agree. Some methods may dissolve partitions. The number of partitions left is given as \code{groups}. If it differs much from \code{k} the values are not comparable with those of other methods, because the number of partitions influences both scores.

Compare methods within splits, as \code{summary} does, because splits differ more than methods. The splits are not independent of each other, all use the same plots and species. A test across splits, or a standard error, would exaggerate the evidence. Whether a method is better in general can only be seen from many data sets.

Prediction of species is one property of a classification. It does not show if partitions are easy to interpret, have diagnostic species, or correspond to syntaxa. Nor is it meant to find the number of partitions, see \code{\link{predstride}} and \code{\link{predstrength}}, and it does not show how well new plots can be assigned. Moreover, the partitions evaluated are those of half of the species, partitions based on all species may be better.
}
\value{
An object of class \code{"predspecies"}, a \code{list} with components:
\item{ scores }{
A \code{data.frame} with a row for each split and each combination: \code{split}, \code{setting}, \code{method}, \code{optimize}, \code{k}, the scores \code{r2} and \code{gain}, the number of partitions left (\code{groups}), and the number of plots in the smallest one (\code{smallest}). Scores are \code{NA} if a method failed.
}
\item{ plots }{
The number of plots used in each split.
}
\item{ nitr }{
The number of splits.
}

The \code{summary} method returns a \code{list}. Component \code{table} is a \code{data.frame} with means over splits, the mean differences to the combination given by \code{reference} (\code{r2.diff}, \code{gain.diff}), and the number of splits in which a combination was better (\code{r2.better}, \code{gain.better}). The \code{print} methods show this table.
}
\references{
McArdle, B. H. and Anderson, M. J. 2001 Fitting multivariate models to community data: a comment on distance-based redundancy analysis. \emph{Ecology}, \bold{82}, 290--297. \doi{10.1890/0012-9658(2001)082[0290:FMMTCD]2.0.CO;2}.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{VegsoupPartition}}, \code{\link{optpred}}, \code{\link{consensus}}, \code{\link{predstride}}, \code{\link{predstrength}}, \code{\link{predregion}}
}
\examples{
require(vegsoup)

data(windsfeld)

#	cover, reduced cover and presence/absence
r <- predspecies(windsfeld, k = 5, vegtrans = c("none", "^0.25", "^0"), seed = 1)
r

#	does optimization help? Compare with the clustering itself
r <- predspecies(windsfeld, k = c(3, 6), decostand = "pa", nitr = 5,
                 optimize = c("none", "optsil", "optpred"), seed = 1)
r

#	compare with another combination
summary(r, reference = 3)

#	values of single splits
head(r$scores)

#	any other method, e.g. average linkage
upgma <- function (Xd, k, ...) {
	cutree(hclust(Xd, method = "average"), k)
}
predspecies(windsfeld, k = 5, method = list("wards", upgma = upgma),
            decostand = "pa", nitr = 5, seed = 1)
}

\keyword{ cluster }
\keyword{ multivariate }
