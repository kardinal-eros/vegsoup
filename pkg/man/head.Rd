\encoding{UTF-8}

\name{head}

\alias{head}
\alias{head,Vegsoup-method}
\alias{head,VegsoupPartition-method}

\alias{tail}
\alias{tail,Vegsoup-method}

\title{ Return the First or Last Part of the Species Matrix }

\description{
  Returns the first or last parts of the species matrix.
}

\usage{
  \S4method{head}{Vegsoup}(x, n = 6L, choice, typeof, ...)
  \S4method{head}{VegsoupPartition}(x, n = 6L, choice, typeof, ...)
  \S4method{tail}{Vegsoup}(x, n = 6L, choice, typeof, ...)
}

\arguments{

  \item{ x }{
	An object inheriting from class \verb{Vegsoup}.
  }
  \item{ n }{
	A single integer. If positive, size for the resulting object. If negative,
	all but the \code{n} last/first plots of \code{x}. Defaults to \code{n =
	6L}.
  }
  \item{ choice }{
	Display the first rows of the species matrix (\code{"species"},
	the default), or the sites data frame (\code{choice = "sites"}).
  }
  \item{ typeof }{
	If choice is \dQuote{species} of which mode should the returned matrix be
	reported (see \code{\link{as.matrix}}). If missing a presence/absence
	species matrix is printed (\code{typeof = "logical"}).
  }
  \item{ \dots }{
	Passed to functions.
  }
}

\section{Methods}{

  \describe{
	\item{ \code{signature(obj = "Vegsoup")} }{
	  \code{head()} (\code{tail()}) returns the first (last) \code{n} rows of
	  the \emph{community matrix} when \code{choice = "species"} and the
	  \code{n} rows of the \emph{sites data frame}.
	}
	\item{ \code{signature(obj = "VegsoupPartition")} }{
	  Same as for class \verb{Vegsoup}, but argument \code{choice} can not be
	  abbreviated. Use \code{\link{typical}} to obtain typical plots of each
	  partition.
	}
  }

}
\note{
  Call the method with named arguments (\code{'choice'} respectively
  \code{'typeof'}). See \sQuote{Examples}.
}
\value{
  A species \code{matrix} or a \code{data.frame} of sites data with \code{n} rows
  (plots).
}

\author{ Roland Kaiser }

\seealso{
\code{\link{as.matrix}} and \code{\link{typical}} in package \pkg{vegsoup}

\code{\link[utils:head]{head}} and \code{\link[utils:head]{tail}} in package \pkg{utils}.
}

\examples{
require(vegsoup)

data(windsfeld)
x <- windsfeld

# print sites or species
head(x, choice = "sites")
head(x, choice = "sp")[, 1:6] # choice can be abbreviated

head(x, choice = "si", n = 3)
tail(x, choice = "sp", typeof = "character", n = 2)[, 1:6]

head(VegsoupPartition(x, k = 2), choice = "sites", n = 2)
}
\keyword{methods}

