\encoding{UTF-8}

\name{row+colnames}

\alias{rownames}
\alias{rownames,Vegsoup-method}

\alias{rownames<-}
\alias{rownames<-,Vegsoup,integer-method}
\alias{rownames<-,Vegsoup,character-method}
\alias{rownames<-,VegsoupPartition,integer-method}
\alias{rownames<-,VegsoupPartition,character-method}

\alias{row.names}
\alias{row.names,Vegsoup-method}

\alias{row.names<-}
\alias{row.names<-,Vegsoup,integer-method}
\alias{row.names<-,Vegsoup,character-method}

\alias{colnames}
\alias{colnames,Vegsoup-method}

\alias{dimnames}
\alias{dimnames,Vegsoup-method}

\alias{names}
\alias{names,Vegsoup-method}

\alias{names<-}
\alias{names<-,Vegsoup,character-method}

\alias{$}
\alias{$,Vegsoup-method}

\alias{$<-}
\alias{$<-,Vegsoup-method}

\title{ Row and Column Names of \code{Vegsoup*} objects }

\description{
Retrieve the row or column names of the species matrix (see \code{\link[vegsoup]{as.matrix}}) or the names of the sites data (see \code{\link{sites}}). Note, the \emph{species} matrix and the \emph{sites} data frame relate to each other by a 1:1 data base schema. Therefore, \code{rownames(x)} (matrix method) and \code{row.names(x)} (data.frame method) return the same and the second method just exists for completeness.
}

\usage{
## species matrix

\S4method{dimnames}{Vegsoup}(x)

\S4method{rownames}{Vegsoup}(x, do.NULL = TRUE, prefix = "row", ...)

\S4method{colnames}{Vegsoup}(x, do.NULL = TRUE, prefix = "col", ...)

\S4method{rownames}{Vegsoup,character}(x) <- value

## sites data

\S4method{row.names}{Vegsoup}(x)

\S4method{row.names}{Vegsoup,character}(x) <- value

\S4method{names}{Vegsoup}(x)

\S4method{names}{Vegsoup,character}(x) <- value

\S4method{$}{Vegsoup}(x, name)

\S4method{$}{Vegsoup}(x, name) <- value
}

\arguments{
  \item{ x }{
    \code{Vegsoup*} object. 
  }
  \item{ name }{
    character. Literal character string or a \link[base]{name}.
  }
  \item{ do.NULL }{
    not used.
  }
  \item{ prefix }{
    not used.
  }
  \item{ ... }{
    not used.
  }
  \item{ value }{
    character or integer vector of length \code{nrow(x)} for \code{rownames} and
    \code{row.names}, a character vector of the same length as \code{names(x)} for
    \code{names}. For \code{$} a vector with a value for each plot, or \code{NULL}
    to remove the variable.
  }
}

\details{
Function \code{dimnames} returns \code{dimnames(as.matrix(x))}. Correspondingly, \code{colnames} equals \code{dimnames(as.matrix(x))[[2]]}. This applies only to the species matrix which is of class \code{matrix}. Note, function \code{names} if called on an object of class \code{matrix} will return \code{NULL} in base \R. Therefore the \code{names} method is only defined for the sites slot and equals \code{names(sites(x))}. As both, the species matrix and the sites data frame, have the same number of rows (plots) in exactly the same order, the \code{\link[base]{rownames}} and \code{\link[base]{row.names}} methods  return identical values for both data partitions (matrices and data.frames respectively).

The \code{"$"} operator can be used to access columns of the sites slot which is of class \code{data.frame} by name and to modify or add columns. Use \code{\link[vegsoup:Extract by Index]{[}} to select plots and species.
}

\value{
Character vectors, a list of these for \code{dimnames}, or the values of a sites variable for \code{$}. \code{$} returns \code{NULL} if there is no such variable. The replacement functions return the modified object.
}

\note{
  Assignment of new rownames can be dangerous and should only be performed with
  care! Of course, valid rownames must have no duplicates nor missing values.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{taxon}}, \code{\link{sites}}, \code{\link{as.matrix}}
}

\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

# access dimnames of species matrix (class 'matrix')
colnames(x) # species-layer replicates
rownames(x) # plot names
dimnames(x)

# return names of sites data (class 'data.frame')
names(x)
row.names(x)

# access names of sites data
x$rock

# set a name
names(x)[1] <- "bar"

# assign a value
if (any(names(x) == "rock")) {
   x$rock <- sqrt(x$rock)
}

# add and remove a variable
x$high <- x$elevation > 810
names(x)
x$high <- NULL

# assign new rownames
rownames(x) <- paste("new", rownames(x), sep = ".")
rownames(x)
}
\keyword{ methods }

