\encoding{UTF-8}

\name{Fidelity}
\docType{methods}

\alias{fidelity}
\alias{fidelity,VegsoupPartition-method}

\alias{FisherTest}
\alias{FisherTest,VegsoupPartition-method}

\alias{Phi}
\alias{Phi,VegsoupPartition-method}

\alias{Indval}
\alias{Indval,VegsoupPartition-method}

\alias{getStat}
\alias{getStat,VegsoupPartitionFidelity-method}

\title{ Calculate Fidelity Values }

\description{
  Method \code{fidelity} calculates fidelity values for objects inheriting
  \code{'VegsoupPartition'} and returns an extended object of class
  \code{\linkS4class{VegsoupPartitionFidelity}}. Function \code{fidelity} is
  based on the implementation of function \code{\link[indicspecies]{strassoc}}
  in \pkg{indicspecies} and offers all its methods plus some more
  (see \sQuote{Details}).

  Functions \code{Phi} and \code{Indval} calculate the \emph{phi} and \emph{Indval}
  statistics according to \code{phi} in package
  \pkg{optpart}, respectively, \code{\link[labdsv:indval]{indval}} of package
  \pkg{labdsv}. Function \code{FisherTest} is a slightly faster alternative to
  \code{fidelity(obj, method = "Fisher")}. \code{Phi} and \code{Indval} are
  also faster implementations compared to \code{fidelity} without option
  \code{fast = TRUE}. All three methods do not return a \code{'VegsoupPartitionFidelity'}
  object, but just the requested statistic! \code{Indval(x)}
  returns the same values as \code{fidelity(x, method = "IndVal.g")}.
}

\usage{
\S4method{fidelity}{VegsoupPartition}(obj, method = "r.g", group = NULL, nboot = 0, alpha = 0.05, c = 1,
		 alternative = "greater", fast = FALSE, verbose = TRUE, ...)

\S4method{FisherTest}{VegsoupPartition}(obj, alternative = "greater")

\S4method{Phi}{VegsoupPartition}(obj)

\S4method{Indval}{VegsoupPartition}(obj, ...)

\S4method{getStat}{VegsoupPartitionFidelity}(obj)
}

\arguments{
  \item{ obj }{
	\code{'VegsoupPartition'} object, \code{'VegsoupPartitionFidelity'} for
	\code{getStat}.
   }
  \item{ method }{
	character. The fidelity measure, see \sQuote{Details}. Upper and lower case
	letters are distinguished.
  }
  \item{ group }{
	integer. Number of a single partition to calculate values for. All
	partitions are used if \code{NULL}.
  }
  \item{ nboot }{
	integer. Number of bootstrap samples to calculate confidence limits, none by default.
	At least \code{2 / alpha} samples are recommended, i.e. 40 for the default of
	\code{alpha}, otherwise the lower limit is the minimum of the samples.
  }
  \item{ alpha }{
	numeric. Significance level of confidence limits.
  }
  \item{ c }{
	numeric. Only for individual based indices (\code{r.ind}, \code{r.ind.g},
	\code{s.ind} and \code{s.ind.g}), the maximum number of individuals (or
	abundance) of a species in a plot. Set it to the maximum of the cover scale,
	e.g. 100 for percent cover.
  }
  \item{ fast }{
	logical. Accelerate computations using package \pkg{parallel}.
  }
  \item{ verbose }{
	display computation status bar.
  }
  \item{ alternative }{
	alternative hypothesis. For \code{fidelity} takes effect only for \code{method = "Fisher"}
  }
  \item{ \dots }{
	For \code{fidelity} additional arguments for \code{method = "fisher.s"}
	and for \code{Indval} arguments passed to \code{\link[labdsv:indval]{indval}}.
  }
}

\details{
Fidelity is calculated from presence/absence of species, except for methods \code{r.ind}, \code{r.ind.g}, \code{s.ind}, \code{s.ind.g} and \code{TCR}, that need abundances. \code{TCR} always uses the original cover values, whereas any standardization set by \code{\link{decostand}} and any transformation set by \code{\link{vegtrans}} apply to the others. Occurrences of a species in different layers are evaluated separately, use \code{\link{layers}} to combine them.

Methods currently implemented for method \code{fidelity} include the following:

  \itemize{
	 \item \code{r:} phi (point-biserial correlation coefficient)
	 \item \code{r.g:} phi, group equalised
	 \item \code{cos:} cosine (Ochiai index)
	 \item \code{cos.g:} cosine (Ochiai index), group equalised
	 \item \code{r.ind:} phi individual based
	 \item \code{r.ind.g:} phi individual based, group equalised
	 \item \code{s.ind:} square root of Indval A times Indval B
	 \item \code{s.ind.g:} square root of Indval A.g * Indval B, group equalised
	 \item \code{IndVal.g:} Indval (A.g times B), group equalised
	 \item \code{IndVal:} square root of Indval (A times B)
	 \item \code{A.g:} Indval A, group equalised
	 \item \code{A:} Indval A
	 \item \code{B:} Indval B
	 \item \code{u.hyp:} Bruelheide's corrected u value (Bruelheide 2000)
	 \item \code{u.binB:} Bruelheide's corrected u value uBinB (Bruelheide 2000)
	 \item \code{u.binA:} Bruelheide's corrected u value uBinA (Bruelheide 2000)
	 \item \code{g:} G statistic
	 \item \code{chi:} chi-square statistic with Yates correction
	 \item \code{Fisher:} Fisher test (Chytry et al. 2002)
	 \item \code{CR:} constancy ratio (Willner et al. 2009)
	 \item \code{TCR:} total cover ratio (Willner 2006, Willner et al. 2009)
  }

  \code{CR} and \code{TCR} divide the constancy, respectively the average cover including zeros,
  of a species in a partition by the highest value among all other partitions. Only the partition with
  the highest value can have a ratio greater than 1, a value of 2 is the traditional threshold for diagnostic
  species. All ratios are zero if the highest constancy is below 20 \% or the highest
  average cover is below 1 \%. Lower limits of 1 \% constancy and 0.1 \% cover restrict ratios to
  a maximum of 100 and 1000. \code{TCR} needs a cover scale in percent.
}
\value{
For \code{fidelity} an object of class \code{\linkS4class{VegsoupPartitionFidelity}}. Values are accessed by \code{getStat} as a \code{matrix} with species as rows and partitions as columns. Bootstrap confidence limits are stored in slots \code{lowerCI} and \code{upperCI}.

For \code{FisherTest} and \code{Phi} a \code{matrix}, and for \code{Indval} a \code{data.frame} of values with species as rows and partitions as columns. Note, \code{FisherTest} returns probabilities, low values indicate high fidelity.
}
\references{
Willner, W., Tichy, L., and Chytry, M. (2009). Effects of different fidelity measures and contexts on the determination of diagnostic species. Journal of Vegetation Science, 20(1):130-137.

Willner, W. (2006). The association concept revisited. Phytocoenologia, 36(1):67-76.

Tichy, L. and M. Chytry. 2006. Statistical determination of diagnostic species for site groups of unequal size. Journal of Vegetation Science 17:809-818.

Chytry, M., Tichy, L., Holt, J., and Botta-Dukat, Z. (2002). Determination of diagnostic species with statistical fidelity measures. Journal of Vegetation Science, 13(1):79-90.

De \enc{Cáceres}{Caceres}, M., Font, X., and Oliva, F. (2008). Assessing species diagnostic value in large data sets: A comparison between phi-coefficient and ochiai index. Journal of Vegetation Science, 19(6):779-788.

De \enc{Cáceres}{Caceres}, M. and Legendre, P. (2009). Associations between species and groups of sites: indices and statistical inference. Ecology, 90(12):3566-3574.

De \enc{Cáceres}{Caceres}, M., Legendre, P., and Moretti, M. (2010). Improving indicator species analysis by combining groups of sites. Oikos, 119(10):1674-1684.

Bruelheide, H. (2000). A new measure of fidelity and its application to defining species groups. Journal of Vegetation Science, 11(2):167-178.
}
\author{
Roland Kaiser, based on code from Miquel De \enc{Cáceres}{Caceres} Ainsa taken from function \code{\link[indicspecies:strassoc]{strassoc}} in package \pkg{indicspecies}.
}
\seealso{
\code{\linkS4class{VegsoupPartitionFidelity}}, \code{\link{SigFidelity}},
\code{\link{isamic}}, \code{\link{compspec}}, \code{\link{Indpower}},
\code{\link{differential}} and \code{\link{Latex}}
}
\note{
  Calculations can be computationally intensive -- be patient.
}
\examples{
require(vegsoup)

data(windsfeld)

x <- VegsoupPartition(windsfeld, k = 2)
f <- fidelity(x)

head(getStat(f))

hist(f)

# species with the highest values in each partition
data(barmstein)
x <- VegsoupPartition(barmstein, k = 2)
f <- fidelity(x, "IndVal.g", verbose = FALSE)
apply(getStat(f), 2, function (x) names(head(sort(x, decreasing = TRUE), 5)))

# the same values
all.equal(getStat(f), as.matrix(Indval(x)), check.attributes = FALSE)

# other measures
head(Phi(x))
head(FisherTest(x))
head(getStat(fidelity(x, "TCR", verbose = FALSE)))

# bootstrap confidence limits
f <- fidelity(x, nboot = 40, verbose = FALSE)
head(cbind(lower = f@lowerCI[, 1], phi = getStat(f)[, 1], upper = f@upperCI[, 1]))
}
\keyword{ methods }
\keyword{ multivariate }

