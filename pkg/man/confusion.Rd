\encoding{UTF-8}

\name{confusion}
\docType{methods}

\alias{confusion}
\alias{confusion,VegsoupPartition,VegsoupPartition-method}

\title{ Confusion Matrix for VegsoupPartition Objects}

\description{
  Cross-classifies each partition (clustering) by actual class membership and
  predicted membership, computes overall accuracy, the Cohen's Kappa statistic
  of agreement and Goodman-Kruskal's lambda.
}

\usage{
  \S4method{confusion}{VegsoupPartition,VegsoupPartition}(obj1, obj2)
}

\arguments{
  \item{ obj1, obj2 }{
    \code{'VegsoupPartition'} object. \code{obj1} is compared with \code{obj2}.
  }
}
\details{
  Method \code{confusion} takes two objects inheriting from class
  \code{\link{VegsoupPartition}} and computes a
  cross-tabulation (contingency table) of reference (observed, \code{obj1})
  vs. comparison (predicted, \code{obj2}) class memberships, and calculates
  the Kappa and Goodman-Kruskal lambda statistics. Both objects need the same
  plots, their order may differ.

  Overall accuracy and Kappa are obtained from the diagonal of the table, thus
  require that partitions correspond to each other. If partitions have names
  (see \code{\link{partitionNames}}) those with the same name correspond. The table
  has all names of both objects, also those that are present in one of them only.
  If there are no common names partitions with the same number correspond, and
  both objects need the same number of partitions. This correspondence is usually not the case for different clustering methods. The symmetric lambda
  statistic does not depend on the numbering.
}
\value{
  A list with the following components:
  \describe{
    \item{ confusion }{
      the cross tabulation of \code{obj1} (rows) and \code{obj2} (columns).
    }
    \item{ correct }{
      the percentage of correctly predicted samples.
    }
    \item{ kappa }{
      the value of the Kappa statistic.
    }
    \item{ lambda }{
      the value of the lambda statistic.
    }
  }
}
\references{
Cohen, J. (1960). A coefficient of agreement for nominal scales.
\emph{Educational and Psychological Measurement} \bold{20}, 37--46.

Goodman, L. A. and Kruskal, W. H. (1954). Measures of association for
cross-classifications. \emph{Journal of the American Statistical Association}
\bold{49}, 732--764.
}
\author{ Roland Kaiser }
\seealso{
\code{\link{VegsoupPartition}},
\code{\link{accuracy}} for further statistics, and to find partitions that correspond to each other,
\code{\link{rand}} if the number of partitions differs
}
\examples{
require(vegsoup)

data(windsfeld)

prt1 <- VegsoupPartition(windsfeld, k = 10, method = "flexible")
prt2 <- VegsoupPartition(windsfeld, k = 10, method = "pam")

confusion(prt1, prt2)

# the same groups with different numbers
prt3 <- VegsoupPartition(windsfeld, clustering = 11 - partitioning(prt1))
r <- confusion(prt1, prt3)
r$correct # not meaningful
r$lambda  # perfect agreement

# partitions with names, one of them is not present in the second object
x <- windsfeld$alliance
prt4 <- VegsoupPartition(windsfeld, clustering = x)
x[x == x[1]] <- setdiff(x, x[1])[1]
prt5 <- VegsoupPartition(windsfeld, clustering = x)
confusion(prt4, prt5)
}
\keyword{ methods }
\keyword{ multivariate }

