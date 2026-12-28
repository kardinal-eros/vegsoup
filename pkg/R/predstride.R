#	Does one more partition improve the prediction of species lists (see optpred)
#	more than it does in random data without a further partition?

#	shrinkage, keep in sync with optpred.f90
.predstride.grid <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 20, 40, 100)

.predstride.tables <- function (n) {
	g <- length(.predstride.grid)
	.Fortran(F_prdtab,
		numplt = as.integer(n),
		numgrd = g,
		grid = .predstride.grid,
		tabprs = double((n + 1)^2 * g),
		tababs = double((n + 1)^2 * g),
		tabnum = double((n + 1) * g))
}

#	optimised partitions for k partitions, a series of integers
#	x: presence/absence as integer matrix, species in rows, no empty rows
#	tab: value of .predstride.tables(ncol(x))
#	start: optional partition into k[1] partitions
.predstride.path <- function (x, k, tab, start, back = FALSE) {
	n <- ncol(x)
	#	Bray-Curtis dissimilarity of presence/absence
	d <- crossprod(x)
	r <- outer(diag(d), diag(d), "+")
	d <- as.dist(1 - 2 * d / pmax(r, 1))
	h <- cutree(hclust(d, method = "ward.D2"), k = k)
	p <- integer(n * length(k))
	if (!missing(start)) p[seq_len(n)] <- as.integer(start)

	r <- .Fortran(F_prdpth,
		pa = x,
		numplt = n,
		numspc = nrow(x),
		mincls = min(k),
		maxcls = max(k),
		start = as.integer(h),
		back = as.integer(back),
		numgrd = tab$numgrd,
		tabprs = tab$tabprs,
		tababs = tab$tababs,
		tabnum = tab$tabnum,
		clusid = p,
		score = double(length(k)))

	return(list(part = matrix(r$clusid, nrow = n), score = r$score))
}

#	exchange species between plots of the same partition
.curveball <- function (x, p, numtrd = 10) {
	r <- .Fortran(F_crvbll,
		pa = x,
		numplt = ncol(x),
		numspc = nrow(x),
		clusid = as.integer(p),
		numcls = as.integer(max(p)),
		numtrd = as.integer(numtrd))$pa
	return(r)
}

predstride <- function (x, k = 15, nitr = 99, seed = NULL, verbose = interactive()) {

	if (!inherits(x, "Vegsoup")) stop("need object of class Vegsoup")
	if (k < 2) stop("meaningless with k = ", k)
	if (nitr < 1) stop("need at least one iteration")
	if (k > nrow(x) - 1) {
		k <- nrow(x) - 1
		warning("k can't exceed number of plots, set k to nrow(x) - 1")
	}
	if (!is.null(seed)) set.seed(seed)

	m <- t(as.logical(x))
	storage.mode(m) <- "integer"
	m <- m[rowSums(m) > 0, , drop = FALSE]
	k <- as.integer(k)
	tab <- .predstride.tables(ncol(m))

	o <- .predstride.path(m, seq_len(k), tab, back = TRUE)
	gain <- diff(o$score)

	#	gain of random data with one partition less
	random <- matrix(0, nrow = nitr, ncol = k - 1)
	if (verbose) {
		pb <- txtProgressBar(min = 1, max = k, char = ".", width = 45, style = 3)
		on.exit(close(pb))
	}
	for (i in seq_len(k - 1)) {
		p <- o$part[, i]
		for (j in seq_len(nitr)) {
			y <- .curveball(m, p)
			random[j, i] <- diff(.predstride.path(y, c(i, i + 1L), tab, p)$score)
		}
		if (verbose) setTxtProgressBar(pb, i + 1)
	}

	r <- data.frame(k = 2:k,
		gain = gain,
		random = colMeans(random),
		upper = apply(random, 2, quantile, probs = 0.95, names = FALSE),
		p.value = (1 + colSums(random >= rep(gain, each = nitr))) / (nitr + 1))

	part <- apply(o$part, 2, function (x) as.integer(factor(x)))
	dimnames(part) <- list(rownames(x), seq_len(k))

	r <- list(gain = r, score = o$score, partitioning = part, nitr = nitr)
	class(r) <- "predstride"
	return(r)
}

print.predstride <- function (x, digits = 3, ...) {
	cat("gain in prediction of species lists by the k-th partition,\n")
	cat("compared with", x$nitr, "random data sets of k - 1 partitions\n\n")
	print(format(x$gain, digits = digits), row.names = FALSE, ...)
	invisible(x)
}

plot.predstride <- function (x, xlab = "Number of partitions", ylab = "Gain in log-likelihood", log = "y", ...) {
	g <- x$gain
	#	gains may be zero or negative, these can't be drawn on a log scale
	y <- g[c("gain", "random", "upper")]
	if (grepl("y", log)) y[y < 1] <- 1
	plot(g$k, y$gain, type = "n", ylim = range(y), xlab = xlab, ylab = ylab, log = log, ...)
	lines(g$k, y$upper, lty = 2)
	lines(g$k, y$random, col = "grey60")
	lines(g$k, y$gain)
	points(g$k, y$gain, pch = ifelse(g$gain > g$upper, 19, 21), bg = "white")
	legend("topright", bty = "n", inset = 0.02,
		legend = c("data", "random data, mean", "random data, 95 % quantile"),
		lty = c(1, 1, 2), col = c("black", "grey60", "black"), pch = c(19, NA, NA))
	invisible(x)
}
