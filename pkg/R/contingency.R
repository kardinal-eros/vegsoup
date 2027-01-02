setGeneric("contingency",
	function (obj, ...)
		standardGeneric("contingency")
)

setMethod("contingency",
	signature(obj = "Vegsoup"),
	function (obj, ...) {
		cl <- match.call()

		if (any(names(cl) == "mode")) {
			if (cl$mode == "R") {
				stop("argument mode not yet implemented for objects of class Vegsoup")
			}
			else {
				stop("omit mode argument for standard behaviour")
			}
		}
		else {
			r <- as.matrix(colSums(obj))
			colnames(r) <- 0
		}
		return(r)
	}
)


setMethod("contingency",
	signature(obj = "VegsoupPartition"),
	function (obj, ...) {
		cl <- match.call()

		if (any(names(cl) == "mode")) {
			if (cl$mode == "R") {
				r <- t(rowsum(as.logical(obj, ...), match(splitAbbr(obj)$layer, layers(obj))))
				colnames(r) <- layers(obj)
			}
			else {
				stop("omit mode argument for standard behaviour")
			}
		}
		else {
			r <- t(rowsum(as.logical(obj), partitioning(obj)))
		}
		return(r)
	}
)
