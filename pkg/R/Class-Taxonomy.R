setClass("Taxonomy",
	representation(
	data = "data.frame",
	#	original data of combined taxa, see combine(), it is part of this class
	#	and not of class Vegsoup to not invalidate saved objects
	combined = "list")
)

setValidity("Taxonomy",
	method = function (object) {
		if (!identical(names(object@data)[1:2], c("abbr", "taxon"))) {
			return("first two columns must be abbr and taxon")
		}
		if (anyDuplicated(object@data$abbr)) {
			return("abbr has to be unique")
		}
		TRUE
	}
)

setMethod("initialize",
	"Taxonomy",
	function(.Object, ..., data) {
		.Object <- callNextMethod(.Object, ...)
		#	prototype
		if (missing(data)) return(.Object)
		
		#	for safety and to ensure validity
		#	as.matrix has effect if abbr is numeric
		data <- as.data.frame(as.matrix(data), stringsAsFactors = FALSE)
		#	data <- as.data.frame(data, stringsAsFactors = FALSE)

		#	bring columns into order		
		if (dim(data)[2] > 2) {
 			sel.abbr.taxon <- match(c("abbr", "taxon"), names(data))
			sel <- seq_along(data)
			data <- data[c(sel[sel.abbr.taxon], sel[-sel.abbr.taxon])]
		} else {
			names(data)[1:2] <- c("abbr", "taxon")
		}
		stopifnot(length(unique(data$abbr)) == nrow(data))
		#	valid strings
		data$abbr <- make.names(data$abbr)
		#	alphabetic order
		data <- data[order(data$abbr), ]		
		#	ensure valid namesand promote rownames
		row.names(data) <- data$abbr <- make.names(data$abbr)

		.Object@data <- data
		validObject(.Object)
		return(.Object)
	}
)