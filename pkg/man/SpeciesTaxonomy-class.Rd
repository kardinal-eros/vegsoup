\encoding{UTF-8}

\docType{class}

\name{SpeciesTaxonomy-class}

\alias{SpeciesTaxonomy-class}

\alias{species,SpeciesTaxonomy-method}

\alias{species<-,SpeciesTaxonomy,Species-method}
\alias{species<-,SpeciesTaxonomy,data.frame-method}

\alias{taxonomy,SpeciesTaxonomy-method}

\alias{taxonomy<-}
\alias{taxonomy<-,SpeciesTaxonomy,Taxonomy-method}
\alias{taxonomy<-,SpeciesTaxonomy,data.frame-method}

\alias{[,SpeciesTaxonomy,ANY,ANY,missing-method}

\alias{$,SpeciesTaxonomy-method}

\alias{bind,SpeciesTaxonomy-method}

\title{ SpeciesTaxonomy Class }

\description{
  A super class containing classes \verb{Species} and \verb{Taxonomy}. The class
  guarantees that both objects match by their primary key (\code{'abbr'}).
}

\section{Objects from the Class}{
  Objects can be created by calls of the form
  \code{new("SpeciesTaxonomy", ...)}, where \code{...} expands to slots
  \emph{'species'} and \emph{'taxonomy'}, each of which is a class as
  indicated by the slot name. Note, class names in package \pkg{vegsoup}
  always start with an uppercase letter. Prefer the constructor function
  \code{\link{SpeciesTaxonomy}}, which returns an object of the same class and
  additionally checks if abbreviations match.
}

\section{Slots}{
  \describe{
	\item{\code{species}:}{Object of class \verb{Species},
	  see class \code{\linkS4class{Species}} for details.
	}
	\item{\code{taxonomy}:}{Object of class \verb{Taxonomy},
	  see class \code{\linkS4class{Taxonomy}} for details.
	}
  }
}

\section{ Methods }{
  Unlike classes \verb{Species} and \verb{Taxonomy} there exists no
  custom initialize method. Therefore, function \code{SpeciesTaxonomy} should
  be used in cases where the data integrity is unsure.

  It is possible to replace one of the slots by the respective replacement method
  (\code{species<-} and \code{taxonomy<-}), which will take care about sub-setting
  of the remaining slot.

  \describe{
 
	\item{ species }{
	  \code{ signature(obj = "SpeciesTaxonomy") }:
		Accessor method for \emph{slot 'species'}
		returning an object of class \code{\linkS4class{Species}}.
	}

	\item{ taxonomy }{
	  \code{ signature(obj = "SpeciesTaxonomy") }:
		Accessor method for \emph{slot 'taxonomy'}
		returning an object of class \code{\linkS4class{Taxonomy}}.
	}

	\item{ bind }{
	  \code{ signature(x = "SpeciesTaxonomy") }:
	  \code{ bind } method to combine two or more objects.
	}

	\item{ $ }{
	  \code{signature(x = "SpeciesTaxonomy")}:
		retrieve column name of \emph{slot 'species'} (see \code{\linkS4class{Species}}).
	}	

	\item{ [ }{
	  \code{signature(x = "SpeciesTaxonomy")}:
		select observations (rows) of \emph{slot 'species'}. Taxa not occurring
		any more are dropped from \emph{slot 'taxonomy'}.
	}

	\item{ taxonomy<- }{
	  \code{signature(obj = "SpeciesTaxonomy", value = "Taxonomy")}:
		replace \emph{slot 'taxonomy'} and subset \emph{slot 'species'} as to
		contain only the taxa given by \code{value}.

	  \code{signature(obj = "SpeciesTaxonomy", value = "data.frame")}:
		as above, \code{value} is coerced to class \verb{Taxonomy}.
	}

	\item{ species<- }{
	  \code{signature(obj = "SpeciesTaxonomy", value = "Species")}:
		replace \emph{slot 'species'} and subset \emph{slot 'taxonomy'} as to
		contain only the taxa given by \code{value}.

	  \code{signature(obj = "SpeciesTaxonomy", value = "data.frame")}:
		as above, \code{value} is coerced to class \verb{Species}.
	}
  }
}

\author{ Roland Kaiser }

\seealso{
  \code{\link{SpeciesTaxonomy}},
  \code{\linkS4class{Species}},
  \code{\linkS4class{Sites}},
  \code{\linkS4class{Taxonomy}},
  \code{\link[vegdata:taxval]{taxval}} in package \pkg{vegdata}.
}
\examples{
require(vegsoup)

showClass("SpeciesTaxonomy")
data(barmstein)
x <- barmstein

# extract from object for demonstration
s <- species(species(x))	# returns a data.frame
t <- taxonomy(taxonomy(x))  # returns a data.frame

# using the new() initialization method
st0 <- new("SpeciesTaxonomy")
slotNames(st0)              # see slots names
st0@species <- species(s)   # species method for class data.frame, returns a 'Species' object
st0@taxonomy <- taxonomy(t) # taxonomy method for class data.frame, returns a 'Taxonomy' object
st0

# supply slot in call to new()
new("SpeciesTaxonomy", species = species(s), taxonomy = taxonomy(t))

# equivalent, preferred and significantly shorter and more transparent interface
st2 <- SpeciesTaxonomy(s, t, verbose = TRUE)
identical(st0, st2)

# modify and subset an object by replacing slots
# in this way we can take subset of species
obj <- st2
obj1 <- obj2 <- obj3 <- obj

# the first 10 species
( taxonomy(obj1) <- taxonomy(obj1)[1:10, ] )

# specific genus
( taxonomy(obj2) <- taxonomy(obj2)[grep("Carex", taxonomy(obj)$taxon), ] )

# get a subset of species, e.g. those occurring in the shrub layer 'sl'
i <- species(obj3)$layer == "sl"
( species(obj3) <- species(obj3)[i, ] )


# combine objects
obj1 <- SpeciesTaxonomy(s, t)

data(windsfeld)
x <- windsfeld
s2 <- species(x)  # returns a class 'Species'
t2 <- taxonomy(x) # returns a class 'Taxonomy'
obj2 <- SpeciesTaxonomy(s2, t2)

( obj <- bind(obj1, obj2) )
}
\keyword{ classes }

