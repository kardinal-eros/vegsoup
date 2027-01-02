setGeneric("Indval",
	function (obj, ...)
		standardGeneric("Indval")
)

setMethod("Indval",
	signature(obj = "VegsoupPartition"),
	function (obj, ...) {
		#	permutations are only needed for probabilities, which are not returned
		allargs <- list(...)
		allargs$numitr <- 1
		res <- do.call(labdsv::indval,
			c(list(as.logical(obj), partitioning(obj)), allargs))$indval
		return(res)
	}
)
