#	Rand index of two partitions of the same plots, the number of partitions may differ
#	Hubert, L. and Arabie, P. (1985) Comparing partitions. Journal of Classification 2:193-218
".rand" <- function (x, adjusted = TRUE) {
	pairs <- function (n) sum(choose(n, 2))
	N <- choose(sum(x), 2)
	n <- pairs(x)             # pairs of plots together in both partitions
	a <- pairs(rowSums(x))    # ... in the first
	b <- pairs(colSums(x))    # ... in the second
	if (!adjusted) return((N + 2 * n - a - b) / N)
	
	e <- a / N * b            # expected value of n
	m <- (a + b) / 2          # maximum of n
	#	both have a single partition, or each plot is a partition of its own
	if (m == e) return(1)
	return((n - e) / (m - e))
}

#	group of each plot, either from an object or a vector
.groups <- function (x) {
	if (inherits(x, "VegsoupPartition")) return(partitioning(x))
	if (!is.atomic(x) || is.null(x) || !is.null(dim(x)))
		stop("need objects of class VegsoupPartition or vectors", call. = FALSE)
	if (anyNA(x)) stop("groups must not have missing values", call. = FALSE)
	if (is.factor(x)) x <- structure(as.character(x), names = names(x))
	return(x)
}

#	groups of the same plots in the same order
.samePlots <- function (x, y) {
	n <- names(x)
	m <- names(y)
	if (length(x) != length(y))
		stop("obj1 and obj2 need the same plots", call. = FALSE)
	#	vectors without names are in the order of plots
	if (!is.null(n) && !is.null(m)) {
		if (anyDuplicated(n) || anyDuplicated(m) || !setequal(n, m))
			stop("obj1 and obj2 need the same plots", call. = FALSE)
		y <- y[match(n, m)]
	}
	return(list(x, y))
}

rand <- function (obj1, obj2, adjusted = TRUE) {
	stopifnot(isTRUE(adjusted) || isFALSE(adjusted))
	p <- .samePlots(.groups(obj1), .groups(obj2))
	if (length(p[[1]]) < 2)
		stop("need at least two plots", call. = FALSE)
	return(.rand(table(p[[1]], p[[2]]), adjusted))
}
