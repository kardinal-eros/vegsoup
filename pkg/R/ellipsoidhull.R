#	ellipsoid hulls around partitions, added to a plot of coordinates
".ellipsoidhull" <- function (x, ...) {
	res <- vector("list", length = getK(x))
	names(res) <- seq_len(getK(x))
	i <- .located(x)
	xy <- as.matrix(coordinates(x))[i, 1:2, drop = FALSE]
	p <- partitioning(x)[i]

	for (i in seq_len(getK(x))) {
		xyi <- xy[p == i, , drop = FALSE]
		#	there is no hull for less than 3 plots
		if (nrow(xyi) >= 3) {
			res[[i]] <- cluster::ellipsoidhull(x = xyi, ...)
		} else {
			res[[i]] <- xy.coords(x = xyi[, 1], y = xyi[, 2])
		}
	}

	points(xy)
	for (i in res) {
		if (inherits(i, "ellipsoid")) lines(predict(i)) else points(i, cex = 2)
	}

	return(invisible(res))
}

#	cluster defines:
#	ellipsoidhull(x, tol=0.01, maxit=5000, ret.wt = FALSE,
#	ret.sqdist = FALSE, ret.pr = FALSE)
#if (!isGeneric("ellipsoidhull")) {
setGeneric("ellipsoidhull",
	function (x, tol = 0.01, maxit = 5000, ret.wt = FALSE,
	ret.sqdist = FALSE, ret.pr = FALSE)
		standardGeneric("ellipsoidhull")
)
#}

setMethod("ellipsoidhull",
	signature(x = "VegsoupPartition"),
	function (x, tol = 0.01, maxit = 5000, ret.wt = FALSE,
	ret.sqdist = FALSE, ret.pr = FALSE)
	.ellipsoidhull(x, tol = tol, maxit = maxit, ret.wt = ret.wt,
		ret.sqdist = ret.sqdist, ret.pr = ret.pr)
)
