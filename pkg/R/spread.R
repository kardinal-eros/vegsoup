#	list occurrences of species in partitions
setGeneric("spread",
	function (obj, condensed = FALSE)
		standardGeneric("spread")
)

setMethod("spread",
	signature(obj = "VegsoupPartition"),
	function (obj, condensed = FALSE) {
	part  <- partitioning(obj)
	X <- as.logical(obj)
	
	if (getK(obj) == 1) {
		stop("single partition is not meaningful for spread", call. = FALSE)
	}
	
	part <- part[ match(rownames(X), names(part)) ]
	res <- apply(X, 2, function (y) part[ y > 0 ])
	
	if (condensed) {
		res <- sapply(res, function (x) sort(unique(x)), simplify = FALSE)
	}
		
	return(res)
	}
)