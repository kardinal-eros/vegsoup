#	Indicator species analysis by Murdoch preference function
#	to do: documentation
setGeneric("murdoch",
	function (x, ...)
		standardGeneric("murdoch")
)
setMethod("murdoch",
	signature(x = "VegsoupPartition"),
	function (x, minplt, ...) {

		if (getK(x) == 1)
			stop("meaningless with k = ", getK(x))
		if (missing(minplt))
			minplt <- 1
		part <- partitioning(x)

		if (any(table(part) == 1)) {
			stop("singleton present")
		}	
		ks <- getK(x)
		#	species with less than minplt occurrences are not evaluated
		res <- matrix(NA_real_, nrow = dim(x)[2], ncol = ks)
		dimnames(res) <- list(colnames(x), 1:ks)
		pval <- matrix(NA_real_, nrow = dim(x)[2], ncol = ks)
		dimnames(pval) <- list(colnames(x), 1:ks)
		res.ls <- vector("list", length = ks)
		names(res.ls) <- 1:ks
		X <- as.logical(x)
		for (i in seq_len(ks)) {
			res.ls[[i]] <- .murdoch(X,
				part == i, minplt = minplt)
			j <- names(res.ls[[i]]$nplots)
			res[j, i] <- res.ls[[i]]$murdoch
			pval[j, i] <- round(res.ls[[i]]$pval, 3)
		}
		return(c(res.ls, list(murdoch = res, pval = pval)))
	}
)