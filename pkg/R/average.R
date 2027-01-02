setGeneric("average",
	function (obj, ...)
		standardGeneric("average")
)

setMethod("average",
	signature(obj = "VegsoupPartition"),
	function (obj, ...) {
		cl <- match.call()
		if (any(names(cl) == "mode")) {
			if (cl$mode == "R") {
				res <- t(rowsum(as.matrix(obj, ...)[colnames(obj), , drop = FALSE],
					match(splitAbbr(obj)$layer, layers(obj))))
				res <- res / contingency(obj, ...)
				#	division by zero
				res[is.na(res)] <- 0
				colnames(res) <- layers(obj)
			} else {
				stop("omit mode argument for standard behaviour")
			}
		} else {
			res <- t(rowsum(as.matrix(obj, ...)[, colnames(obj), drop = FALSE],
				partitioning(obj)))
			res <- res / contingency(obj)
			#	division by zero
			res[is.na(res)] <- 0
			colnames(res) <- sort(unique(partitioning(obj))) # as returned by rowsum()
			rownames(res) <- colnames(obj)
		}
		return(res)
	}
)