\encoding{UTF-8}

\name{optimize}
\docType{methods}

\alias{optsil}
\alias{optsil-methods}
\alias{optsil,VegsoupPartition-method}

\alias{optindval}
\alias{optindval-methods}
\alias{optindval,VegsoupPartition-method}

\alias{opttdv}
\alias{opttdv-methods}
\alias{opttdv,VegsoupPartition-method}

\alias{optpred}
\alias{optpred-methods}
\alias{optpred,VegsoupPartition-method}

\alias{remos}
\alias{remos-methods}
\alias{remos,VegsoupPartition-method}

\title{ Optimize Partitioning }

\description{
Modify the partitioning of an object as to optimize silhouette widths (distance based methods) or \enc{Dufrêne}{Dufrene} and Legendre's indicator value (original data) or the total differential value or the prediction of species lists (both presence/absence).
}

\usage{
\S4method{optsil}{VegsoupPartition}(x, maxitr = 100, verbose = FALSE, ...)

\S4method{optindval}{VegsoupPartition}(x, maxitr = 100, minsiz = 5, verbose = FALSE, ...)

\S4method{opttdv}{VegsoupPartition}(x, maxitr = 100, minsiz = 5, verbose = FALSE, ...)

\S4method{optpred}{VegsoupPartition}(x, maxitr = 100, verbose = FALSE, nstart = 0,
        weight = 0, range = 10, seed = NULL,
        criterion = c("loo", "betabinomial", "ml", "sc", "gkv", "gower"), ...)

\S4method{remos}{VegsoupPartition}(x, lim = -0.001, method = 2, maxitr = Inf, verbose = FALSE, ...)
}

\arguments{
  \item{ x }{
    \code{'VegsoupPartition'} object.
  }
  \item{ maxitr }{
    integer. The maximum number of iterations to perform. For \code{optpred} an iteration visits all plots. For \code{remos} the first iteration only evaluates the partitioning of \code{x}, there is no limit by default.
  }
  \item{ verbose }{
	logical. Print elapsed CPU time.
  } 
  \item{ lim }{
    numeric. A threshold of silhouette width for misclassified objects. It is basically close to zero but can be changed to any value between -1 and 0.
  }
  \item{ method }{
    integer. 1 for REMOS1, 2 for REMOS2, defaults to 2.
  }
  \item{ minsiz }{
    integer. The minimum size of the partition to consider reassigning a sample out of. For \code{opttdv} at least 1.
  }
  \item{ nstart }{
    integer. The number of random partitions used as start in addition to the partitioning of \code{x}. The best result is returned.
  }
  \item{ weight }{
    numeric. The weight of the location of plots, 0 to use only the species lists. See \sQuote{Details}.
  }
  \item{ range }{
    numeric. The distance in km at which the influence of a neighbour falls to 37 per cent. Only used if \code{weight} is not 0.
  }
  \item{ seed }{
    set the random number generator to make results with random starts reproducible.
  }
  \item{ criterion }{
    character. The criterion of \code{optpred}, either \code{"loo"}, each plot is left out in turn (the default), or \code{"betabinomial"}, the marginal likelihood of a beta-binomial model. \code{"ml"}, \code{"sc"}, \code{"gkv"} and \code{"gower"} are meant for comparison. See \sQuote{Details}.
  }
  \item{ \dots }{
    arguments passed to \code{\link{as.dist}} (\code{optsil}) or
    \code{\link{as.matrix}} (\code{optindval}), not used by \code{opttdv},
    \code{optpred} and \code{remos}.
  }
}

\details{
\code{optsil} uses the procedure of the same name by David W. Roberts, taken from package \pkg{optpart}, to polish an existing clustering. A higher mean silhouette width does not mean that partitions predict other species better, see \sQuote{Optimization and prediction}.

\code{optindval} uses the procedure of the same name by David W. Roberts, taken from package \pkg{optpart}. This method maximizes the sum of the highest indicator values (Indval) of \enc{Dufrêne}{Dufrene} and Legendre of all species. Each iteration carries out the best of all reassignments of a single plot, until there is no improvement. The Fortran code was rewritten to be faster.

\code{opttdv} maximizes the total differential value (TDV) of Monteiro-Henriques (2025), see \code{\link{tdv}}. Each iteration carries out the best of all reassignments of a single plot, until there is no improvement (hill climbing). The result is a local optimum and depends on the partitioning of \code{x}. High values are often obtained by separating a few outlying plots from all others. It is therefore advisable to start from a meaningful partitioning and to set \code{minsiz} not too low. Partitions smaller than \code{minsiz} are left as they are or grow, they are not dissolved. The method was written for \pkg{vegsoup}. The default \code{minsiz = 5} differs from package \pkg{diffval}, where the minimum group size is 1 (\code{min_g_size = 1}). With \code{minsiz = 1} the search returned the same partitions as \code{optim_tdv_hill_climb} of that package from the same start in all of 28 comparisons. A higher total differential value does not mean that partitions predict other species better, see \sQuote{Optimization and prediction}. Package \pkg{diffval} by the author of the method has more optimization algorithms, among them random starts.

\code{optpred} maximizes how well the partitions predict the species list of a plot that is left out. The probability of a species is its frequency in the partition of the plot, calculated without the plot itself. It is shrunken towards the frequency in the whole data set, so that single occurrences in small partitions count little. The strength of the shrinkage is estimated from the data. The criterion is the sum of the log-likelihoods of presences and absences of all species in all plots. Plots are visited in turn and moved to the partition that increases the criterion most, until no plot moves. The result is a local optimum. It may depend on the partitioning of \code{x} and on the order of plots, and partitions may be dissolved. Cover values and the dissimilarity set by \code{\link{vegdist}} are not used, and layers count as species of their own. The criterion is not suited to choose the number of partitions: it usually increases with \code{k}, also for data without any groups, because plots are assigned by their own species lists, see \code{\link{predstride}} for a comparison with random data. If species richness differs strongly between plots, partitions may reflect richness. The idea to form groups that best predict binary properties goes back to the maximal predictive classification of Gower (1974), who counted correct predictions instead of using probabilities. The method was written for \pkg{vegsoup}.

With \code{criterion = "betabinomial"} plots are not left out. Instead, the frequency of a species in a partition is treated as unknown, with a beta distribution whose mean is the frequency in the whole data set, and all possible values are averaged. The criterion is the logarithm of this marginal likelihood, summed over species and partitions. The strength of the prior is estimated from the data, as is the shrinkage of the default. Everything else, including random starts and location, works in the same way. In a comparison of 35 data sets partitions found by this criterion predicted species that were not used for the classification slightly better than those of the default in most data sets, but the gain was small. It takes two to three times as long. Values of different criteria can not be compared with each other. Functions \code{\link{predstride}}, \code{\link{consensus}} and \code{\link{predict}} always use the default criterion.

The other criteria were proposed in different fields and are provided for comparison. They are optimized in the same way, but there is no shrinkage towards the frequencies in the whole data set, and plots are not left out. With \eqn{c} the number of plots with a species in a partition and \eqn{m} the number of plots of the partition, the sum over all species and partitions is maximized of
\describe{
\item{\code{"ml"}}{\eqn{c \ln(c/m) + (m - c) \ln(1 - c/m)}{c * log(c/m) + (m - c) * log(1 - c/m)}, the maximum likelihood, up to a constant factor the information content used in information analysis (Williams et al. 1966).}
\item{\code{"sc"}}{\eqn{\ln B(c + 1/2, m - c + 1/2) - \ln B(1/2, 1/2)}{log(B(c + 1/2, m - c + 1/2)) - log(B(1/2, 1/2))} with the beta function \eqn{B}, a marginal likelihood as with \code{"betabinomial"}, but with the same prior for all species.}
\item{\code{"gkv"}}{\eqn{\ln B(c + 1, m - c + 1)}{log(B(c + 1, m - c + 1))}, and in addition \eqn{\ln m!}{log(m!)} once for each partition, the stochastic complexity of Gyllenberg et al. (1997) for a given number of partitions.}
\item{\code{"gower"}}{\eqn{\max(c, m - c)}{max(c, m - c)}, the number of correct predictions, if a species is expected in all plots of a partition where it occurs in more than half of them, and nowhere else (Gower 1974).}
}
In the comparison of 35 data sets described below \code{"ml"} was about as good as \code{"betabinomial"}. \code{"gower"} predicted other species worse than the clustering it started from in all data sets. \code{"sc"} and \code{"gkv"} dissolve many partitions: of 7.5 on average 5.4 and 3.4 were left. If the number of partitions is to be kept, they are not suited.

The local optimum found from a single start may be far from the best one, especially in large data sets. With \code{nstart} the procedure is repeated from random partitions. In a data set of 511 plots on siliceous screes 40 random starts improved the prediction of species not used for the classification considerably, 12 were not enough. This depends on the data: in a comparison of 35 data sets of up to 400 plots, the best of 15 starts did not predict such species better on average than a single start from a Ward clustering. Use \code{verbose = TRUE} to see how many starts reached the best result. If it is only one, use more. If different results are almost equally good, there is no single best partition. Partitions found from a random start are numbered, and named, according to the largest overlap with those of \code{x}.

With \code{weight} the location of plots counts too. Each pair of plots in the same partition adds to the criterion, the more the closer they are, and minus the value expected without any spatial pattern. If all neighbours of a plot are in the same partition this counts about as much as \code{weight} units of log-likelihood (or correct predictions with \code{criterion = "gower"}). Partitions may still occur in several distant areas. Plots without coordinates are classified by their species only. Start with a small weight, e.g. 3, and compare the result with that of \code{weight = 0}. In data with short species lists and many plots at each site location helps to find the groups. Otherwise the gain is small, and high weights do harm: partitions then reflect floristic regions rather than types of vegetation, and the criterion does not warn of this.

\code{remos} implements the REMOS1 and REMOS2 algorithms of Lengyel et al. (2021). In each iteration REMOS1 moves the plot with the lowest silhouette width to its neighbour partition, REMOS2 moves all plots with a silhouette width below \code{lim}. The algorithms end if there are no such plots, or if a partitioning is met again. The result is the partitioning with the fewest negative silhouette widths of all iterations, and among those the one with the lowest absolute sum of negative silhouette widths. Partitions may vanish. Up to version 0.3-11 the partitioning following the best one was returned if the algorithm ended in a loop.
}

\section{Optimization and prediction}{
All methods find partitions with a better value of their own criterion. This does not mean that the partitions are better in other respects. In a comparison of 35 data sets, mostly from the Eastern Alps, plots were classified by a random half of the species, and the partitions were judged by how well they predict the other half (adjusted \eqn{R^2}{R2}, means of 5 and 10 partitions). Dissimilarities were those of presence/absence, \code{optindval} was not included.

Ward clustering of presence/absence reached 0.296. From this start \code{optpred} gave 0.303 (0.304 with \code{criterion = "betabinomial"}), a small gain. \code{remos} made hardly any difference (0.296), \code{optsil} was slightly worse (0.288), and \code{opttdv} was worse (0.274 with \code{minsiz = 5}, 0.269 with \code{minsiz = 1}). Searching harder for the best value of a criterion can increase the loss: with 10 partitions, the best of 15 starts (six clusterings and nine random partitions) compared with a single one reduced the value from 0.325 to 0.292 for \code{optsil} and from 0.296 to 0.246 for \code{opttdv} (with \code{minsiz = 1}). For \code{optpred} it hardly changed (0.339 and 0.338), but large data sets may differ, see \sQuote{Details}.

\code{optpred} is of most use if the start is poor. From a Ward clustering of untransformed cover it increased the value from 0.228 to 0.294, which is about what the clustering of presence/absence reaches without it.

This is no judgement on the methods for their own purposes, that is compact partitions (\code{optsil}, \code{remos}) or many differential species (\code{opttdv}). Results differ between data sets, use \code{\link{predspecies}} for a comparison with your own data.
}

\value{
Returns a modified object of class \code{'VegsoupPartition'} with optimized classification. This means an object having a possibly changed partitioning vector.
}

\references{
\enc{Dufrêne}{Dufrene}, M. and Legendre, P. 1997 Species assemblages and indicator species: The need for a flexible asymmetrical approach. \emph{Ecological Monographs}, \bold{67},345--366.

Gower, J. C. 1974 Maximal predictive classification. \emph{Biometrics}, \bold{30}, 643--654. \doi{10.2307/2529229}.

Gyllenberg, M., Koski, T. and Verlaan, M. 1997 Classification of binary vectors by stochastic complexity. \emph{Journal of Multivariate Analysis}, \bold{63}, 47--72.

Lengyel, A., Roberts, D. W. and \enc{Botta-Dukát}{Botta-Dukat}, Z. 2021 Comparison of silhouette-based reallocation methods for vegetation classification. \emph{Journal of Vegetation Science}, \bold{32}, e12984. \doi{10.1111/jvs.12984}.

Monteiro-Henriques, T. 2025 TDV-optimization: A novel numerical method for phytosociological tabulation. \emph{Vegetation Classification and Survey}, \bold{6}, 99--127. \doi{10.3897/VCS.140466}.

Rousseeuw, P. 1987 Silhouettes: A graphical aid to the interpretation and validation of cluster analysis. \emph{Journal of Computational and Applied Mathematics}, \bold{53},53--65.

Roberts, D. 2015 Vegetation classification by two new iterative reallocation optimization algorithms. \emph{Plant Ecology}, \bold{216}, 741--758.

Williams, W. T., Lambert, J. M. and Lance, G. N. 1966 Multivariate methods in plant ecology. V. Similarity analyses and information-analysis. \emph{Journal of Ecology}, \bold{54}, 427--445. \doi{10.2307/2257960}.
}

\author{ Roland Kaiser, implemented for vegsoup using David W. Roberts' \code{optsil} and \code{optindval} procedures of package \pkg{optpart} and Attila Lengyel's REMOS method.
}

\examples{
require(vegsoup)
data(windsfeld)

x <- VegsoupPartition(windsfeld, k = 5)

xs <- optsil(x, verbose = TRUE)
xi <- optindval(x, verbose = TRUE)
confusion(xs, xi)

xt <- opttdv(x, verbose = TRUE)
confusion(x, xt)

xp <- optpred(x, verbose = TRUE)
confusion(x, xp)

# random starts
xp <- optpred(x, nstart = 10, seed = 1, verbose = TRUE)

# marginal likelihood of a beta-binomial model
xb <- optpred(x, criterion = "betabinomial", verbose = TRUE)
confusion(xp, xb)

# number of correct predictions, for comparison
xg <- optpred(x, criterion = "gower", verbose = TRUE)

# neighbours within some hundred metres count too
xl <- optpred(xp, weight = 3, range = 0.2)
confusion(xp, xl)

xr <- remos(x, verbose = TRUE)
confusion(xs, xr)

# compare methods
c(start = tdv(x)$tdv, opttdv = tdv(xt)$tdv)
sapply(list(start = x, optsil = xs, remos = xr),
       function (x) mean(silhouette(x)[, "sil_width"]))

op <- par(mfrow = c(1, 2), pty = "s")
plot(silhouette(x))
plot(silhouette(xr))
par(op)
}
\seealso{
\code{\link[labdsv:indval]{indval}},
\code{\link[cluster:silhouette]{silhouette}},
\code{\link{tdv}},
\code{\link{predstride}},
\code{\link{predspecies}},
\code{\link{VegsoupPartition}} for dissimilarities that include location,
\code{\link{confusion}}
}
\keyword{ methods }
\keyword{ cluster }

