\encoding{UTF-8}

\name{coverscale}

\alias{Coverscale}
\alias{crosswalk}

\alias{coverscale}
\alias{coverscale,Vegsoup-method}

\alias{coverscale<-}
\alias{coverscale<-,Vegsoup-method}
\alias{coverscale<-,Vegsoup,character-method}
\alias{coverscale<-,Vegsoup,Coverscale-method}

\alias{is.ordinal}
\alias{is.ordinal,Coverscale-method}
\alias{is.ordinal,Vegsoup-method}

\alias{is.continuous}
\alias{is.continuous,Coverscale-method}
\alias{is.continuous,Vegsoup-method}

\alias{is.occurrence}
\alias{is.occurence}
\alias{is.occurrence,Coverscale-method}
\alias{is.occurrence,Vegsoup-method}

\title{ Set or Retrieve an Abundance Scale for \code{Vegsoup*} Objects }

\description{
  Function \code{Coverscale} creates an object of class
  \code{\linkS4class{Coverscale}} containing the definition of an ordinal scale,
  or alternatively of a continuous scale (counts, frequencies or percentages).
  Objects of this class are mandatory for \verb{Vegsoup} and its extending
  classes. Method \code{coverscale} retrieves or sets the scale of a
  \verb{Vegsoup*} object. Any scale can be converted to any other ordinal scale
  or to percentage cover, function \code{crosswalk} shows how codes are translated.
}

\usage{
Coverscale(name, codes, lims)

\S4method{coverscale}{Vegsoup}(x)

\S4method{coverscale}{Vegsoup,Coverscale}(x) <- value

\S4method{coverscale}{Vegsoup,character}(x) <- value

\S4method{is.ordinal}{Vegsoup}(x)

\S4method{is.continuous}{Vegsoup}(x)

\S4method{is.occurrence}{Vegsoup}(x)

crosswalk(from, to)

is.occurence(x) # deprecated, use is.occurrence
}

\arguments{
  \item{ name }{
	character. The name of a built in abundance scale, partial matches are
	allowed, or a name for a user supplied definition. If missing, the names of
	all built in scales are printed.
  }
  \item{ codes }{
	character. Vector assigning the level codes (ordinal scales).
	Do not define a code for absences.
  }
  \item{ lims }{
	numeric. Vector defining the mean percentage cover for each entry
	in \code{codes}. Do not define zero.
  }
  \item{ x }{
	A \code{Vegsoup*} object.
  }
  \item{ value }{
	A \code{Coverscale} object or a \code{character} specifying a coverscale as accepted by
	argument name of function \code{Coverscale}.
  }
  \item{ from, to }{
	A \code{Coverscale} object, the name of a built in scale, or a \code{Vegsoup*}
	object, whose scale is used. Scale \code{from} must be ordinal.
  }
}

\details{
The constructor function \code{Coverscale} creates an object of class
\code{"Coverscale"}, whereas method \code{coverscale} (lower case letters!)
returns the abundance scale of a \code{Vegsoup*} object.

\strong{Ordinal scales} translate codes to the mean cover of the class in
percent whenever a numeric matrix is requested, see \code{\link{as.numeric}}. The
built in scales are:
\tabular{ll}{
  \code{"braun.blanquet"} \tab Braun-Blanquet, extended: r, +, 1, 2m, 2a, 2b, 3, 4, 5\cr
  \code{"braun.blanquet2"} \tab Braun-Blanquet, original: r, +, 1, 2, 3, 4, 5\cr
  \code{"hult"} \tab Hult, Sernander, Du Rietz: 1 to 5\cr
  \code{"ordinal"} \tab extended Braun-Blanquet scale coded as 1 to 9 (Van der Maarel)\cr
  \code{"domin"} \tab Domin (Currall 1987): +, 1 to 9, X\cr
  \code{"carolina"} \tab North Carolina (Peet & Roberts 2013): 1 to 9, X\cr
  \code{"doing"} \tab Doing: r, p, a, m, 01 to 10\cr
  \code{"doing2"} \tab Barkman, Doing & Segal (1964)\cr
  \code{"londo"}, \code{"londo2"} \tab Londo, with two different spellings of codes\cr
  \code{"dengler"} \tab Dengler: r, +, 1, A, B, 3, 4, 5\cr
  \code{"pfadenhauer"}, \code{"pfadenhauer2"} \tab Pfadenhauer et al. (1986), and with rounded means\cr
}
Print the scale to see all codes and values, e.g. \code{Coverscale("domin")}.

The mean cover of class 4 of the scales of Braun-Blanquet is 62.5 percent, the
centre of the class (50 to 75 percent), see Dengler & Dembicz (2023) for a
discussion of such values. Before version 0.3-43 it was 68 percent, the value used
by Turboveg. Objects created with these versions keep it, assign the scale again to
update them, e.g. \code{coverscale(x) <- "braun.blanquet"}.

\strong{Continuous scales} have a value of \code{NULL} for slots \emph{'codes'}
and \emph{'lims'}. The built in scales are \code{"percentage"},
\code{"frequency"}, \code{"counts"} and \code{"as.is"}. All treat the data as it
is and do not translate it. \code{"as.is"} is appropriate, for example, if
ordinal codes should be used as numbers.

\strong{Presence/absence} is represented by scale \code{"pa"}.

The methods \code{is.continuous}, \code{is.ordinal} and \code{is.occurrence}
test the type of the scale of an object. Note, \code{is.continuous} is also
\code{TRUE} for scale \code{"pa"}.

The replacement method assigns a different scale and transforms the cover values
if necessary. The original values are lost. See section \sQuote{Conversion}.
}

\section{Conversion}{
All scales are converted by the same method, percentage cover is their common
currency:
\itemize{
  \item to \code{"pa"} from any other scale.
  \item to an ordinal scale. Codes are first translated to the mean cover of
	their class (\emph{slot 'lims'}). Cover is then assigned to the class of the
	new scale that contains it. A class includes its upper limit, 25 percent is
	\code{"2b"} and not \code{"3"} in the scale of Braun-Blanquet. Values must
	not exceed 100.
  \item among scales with classes of abundance. The classes r, +, 1 and 2m of
	the scale of Braun-Blanquet stand for the number of individuals at a cover
	below 5 percent. The mean covers assigned to them are conventions that differ
	between scales. These classes, and their equivalents in the scales
	\code{"ordinal"}, \code{"dengler"}, \code{"doing"} and \code{"doing2"}, are
	matched among each other, and have the same cover (0.3, 0.7, 3 and 4 percent)
	if the new scale has no such classes. This also applies to user supplied
	variants of the scale of Braun-Blanquet.
  \item from an ordinal scale to \code{"percentage"}. Codes are replaced by mean
	covers, as in \code{\link{as.numeric}}. A scale \code{"as.is"} takes codes as
	numbers, if they are. Classes can't be converted to counts or frequencies.
}
The limits of classes are known for the built in scales. For user supplied scales
they are derived from the mean covers: the limit between two neighbouring classes
is one of 1, 5, 12.5, 25, 50 or 75 percent if there is one in between, and else
the geometric mean of the two.

Conversion can't add information. Details are lost if the new scale has fewer or
other classes, and if it has more classes only some of them are used. The class
\code{"2"} of the original scale of Braun-Blanquet, for example, is always assigned
to \code{"2b"}, which contains its mean cover. \code{"2m"} is assigned to covers
between 3.5 and 5 percent, although the number of individuals is unknown. Of the
overlapping classes of the scale of Londo only the main ones are assigned, but not
\code{"1-"} or \code{"1+"}. Presence/absence has no cover, 1 percent is assumed
with a warning. Use \code{crosswalk} to inspect the result beforehand.
}

\value{
Function \code{Coverscale} and method \code{coverscale} return an object of class
\code{\linkS4class{Coverscale}}. The replacement method returns the modified
\code{Vegsoup*} object. Function \code{crosswalk} returns a \code{data.frame} with
a row for each code of scale \code{from}, its mean cover (\code{from.cover}), the
corresponding code in scale \code{to}, and the mean cover of that code
(\code{to.cover}). All other methods return a logical value.
}

\references{
There are many textbooks dealing with coverscales. A recent treatment is found
in:

Peet, R.K. & Roberts D.W. (2013). Classification of natural and semi-natural vegetation. In Vegetation Ecology (van der Maarel, E. & Franklin, J. eds). Wiley-Blackwell.

Barkman, J.J., Doing, H. & Segal, S. (1964). Kritische Bemerkungen und \enc{Vorschläge}{Vorschlaege} zur quantitativen Vegetationsanalyse. Acta Botanica Neerlandica, 13:394-419.

Currall, J. (1987). A transformation of the Domin scale. Vegetatio, 72(2):81-87.

Dengler, J. & Dembicz, I. (2023). Should we estimate plant cover in percent or on ordinal scales? Vegetation Classification and Survey, 4:131-138. \doi{10.3897/VCS.98379}

Pfadenhauer, J., Poschlod, P., and Buchwald, R. (1986). \enc{Überlegungen}{Ueberlegungen} zu einem Konzept geobotanischer \enc{Dauerbeobachtungsflächen}{Dauerbeobachtungsflaechen} \enc{für}{fuer} Bayern, Teil I. Berichte der ANL, 10:41-60.
}

\author{ Roland Kaiser }

\seealso{
  \code{\link{Coverscale-class}},
  \code{\link{BraunBlanquetReduce}},
  \code{\link{Vegsoup}},
  \code{\link[vegdata]{tv.coverperc}} in package \pkg{vegdata} and
  \code{\link[vegan]{coverscale}} in package \pkg{vegan} for the
  ancestor of this implementation.
}

\examples{
# show built in coverscales
Coverscale()

# test properties of coverscale objects
is.ordinal(Coverscale("ordinal"))
is.occurrence(Coverscale("pa"))
is.continuous(Coverscale("percentage"))

# codes and mean cover of a built in scale
Coverscale("domin")

# create coverscale from scratch
Coverscale("foo", letters[1:5], c(1, 5, 20, 50, 80))

# real data
data(barmstein)
x <- barmstein

# print reports name of coverscale
x
coverscale(x)

# test properties of Vegsoup object
is.ordinal(x)
is.continuous(x)
is.occurrence(x)

# codes are translated if a numeric matrix is requested
as.character(x)[1:2, 1:5]
as.numeric(x)[1:2, 1:5]

# use the replacement method to transform cover values,
# from the 9 point to the 7 point Braun-Blanquet scale
x1 <- x2 <- x

coverscale(x1) <- "braun.blanquet2"
coverscale(x2) <- Coverscale("braun.blanquet2")

identical(coverscale(x1), coverscale(x2))
table(species(x)$cov)
table(species(x1)$cov)

# to the scale of Domin
x3 <- x
coverscale(x3) <- "domin"
table(species(x)$cov, species(x3)$cov)

# how codes are translated
crosswalk("braun.blanquet", "domin")
crosswalk("londo", "braun.blanquet")

# mean percentage cover
x4 <- x
coverscale(x4) <- "percentage"
table(species(x)$cov, species(x4)$cov)

# presence/absence
coverscale(x1) <- "pa"
table(species(x1)$cov)

# from percentage cover to an ordinal scale
y <- coenoflex(30, 20, seed = 1)
coverscale(y)@name
coverscale(y) <- "braun.blanquet"
table(species(y)$cov)
}

\keyword{ methods }

