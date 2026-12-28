\encoding{UTF-8}

\name{VegsoupPartitionFidelity-class}
\Rdversion{1.1}
\docType{class}

\alias{VegsoupPartitionFidelity-class}

\title{ VegsoupPartitionFidelity Class }

\description{
A class extending class \code{\linkS4class{VegsoupPartition}}.
}

\section{ Objects from the Class }{
Objects can be created by calls to the function \code{\link{fidelity}}.

}

\section{Slots}{
  Class slots extending \verb{VegsoupPartition}
  \describe{
    \item{\code{stat}:}{
      Object of class \verb{matrix} containing the fidelity values.
     }
    \item{\code{fisher.test}:}{
      Object of class \verb{matrix} containing a Fisher test giving
      the significance of fidelity values.
    }
    \item{\code{lowerCI}:}{
      Object of class \verb{matrix} containing the lower limits of bootstrap
      confidence intervals. All values are \code{NA} if no bootstrap was
      performed (see argument \code{nboot} of \code{\link{fidelity}}).
    }
    \item{\code{upperCI}:}{
      As above, but the upper limits.
    }
    \item{\code{nboot}:}{
      Object of class \verb{integer} giving the number of bootstrap
      replicates performed. See above.
    }
    \item{\code{fidelity.method}:}{
      Object of class \verb{character} giving the name of the method.
    }
  }
}

\section{Extends}{
Class \code{\linkS4class{VegsoupPartition}}, directly.
Class \code{\linkS4class{Vegsoup}}, by class \verb{VegsoupPartition}, distance 2.
}

\section{Methods}{
  These generic methods below apply to objects inheriting
  \verb{VegsoupPartitionFidelity}. All other methods defined for classes
  \code{\linkS4class{VegsoupPartition}} or
  \code{\linkS4class{Vegsoup}} apply also by direct inheritance
  (See \sQuote{Extends}).
  \describe{
    \item{ getStat }{
      returns \emph{slot 'stat'}, the matrix of fidelity values.
    }
    \item{ summary }{
      prints a summary, see \code{\link{summary}}.
    }
    \item{ hist }{
      plots a histogram of the fidelity values, see \code{\link{hist}}.
    }
    \item{ Latex }{
      writes a synoptic table with species ordered by fidelity, see
      \code{\link{Latex}}.
    }
    \item{ decostand<-, vegdist<- }{
      recompute the partitioning. The fidelity values are dropped if this is the
      case, see \code{\link{vegdist}}.
    }
  }
}

\author{ Roland Kaiser }

\seealso{
\code{\link{fidelity}},
\code{\linkS4class{VegsoupPartition}},
\code{\linkS4class{VegsoupOptimstride}}
}

\examples{
showClass("VegsoupPartitionFidelity")

data(barmstein)

x <- fidelity(VegsoupPartition(barmstein, k = 2),
              method = "IndVal")
x

# the values of the index
head(getStat(x))

# p-values of Fisher's exact test
head(slot(x, "fisher.test"))
}

\keyword{ classes }

