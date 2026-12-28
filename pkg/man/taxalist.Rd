\encoding{UTF-8}

\name{taxalist}
\docType{methods}

\alias{taxalist}
\alias{taxalist-methods}
\alias{taxalist,Vegsoup-method}

\alias{relevee}
\alias{relevee-methods}
\alias{relevee,Vegsoup-method}

\title{ Species and Relevee Listings }

\description{
  Function \code{taxalist} simply returns a list of taxon names and a corresponding
  unique key \code{"abbr"}. A listing for a particular plot (a single \enc{relevé}{releve}) can be
  obtained with function \code{relevee}.
}

\usage{
\S4method{taxalist}{Vegsoup}(obj, layered)

\S4method{relevee}{Vegsoup}(obj, plot, format = FALSE)
}

\arguments{
  \item{ obj }{
    A \code{Vegsoup*} object.
  }
  \item{ layered }{
    Return species list with layers, defaults to \code{FALSE}. See
    \sQuote{Details}.
  }  
  \item{ format }{
    logical. If \code{TRUE} return formatted text instead of a list.
  }
  \item{ plot }{
    Index or character giving a rowname (\code{rownames(obj)}), defaults to \code{1}, the first plot
    in the data set.
  }
}

\details{
  If \code{layered = TRUE} also return all layers where a species occurs.
}

\value{
  For \code{taxalist} a \code{"data.frame"} returned invisibly. If
  \code{layered = FALSE} it has a row for each taxon and all columns of the
  taxonomy, among them the unique taxon key (\code{'abbr'}) and the full taxon name
  (\code{'taxon'}). If \code{layered = TRUE} it has a row for each combination of
  taxon and layer and three columns, \code{'abbr'}, \code{'layer'} and
  \code{'taxon'}.

  For \code{relevee} a list with components \code{species} and \code{sites}, or a
  character vector of lines if \code{format = TRUE}.
}

\seealso{
\code{\link{taxon}}, \code{\link{splitAbbr}}, \code{\link{shapeSpecies}}
}

\author{ Roland Kaiser }

\examples{
data(barmstein)
x <- barmstein

# including abbreviations
l <- taxalist(x)
head(l)

l <- taxalist(x, layered = TRUE)
head(l)

# scientific taxon names only
taxon(x)

# plot listing
relevee(x, 1)

relevee(x, "bs01") # equal to the above

relevee(x, 1, format = TRUE)
}
\keyword{methods}
