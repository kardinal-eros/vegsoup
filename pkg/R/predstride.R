#	Does one more partition improve the prediction of species lists (see optpred)
#	more than it does in random data without a further partition?

#	shrinkage, keep in sync with optpred.f90
.predstride.grid <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 20, 40, 100)

#	x: presence/absence as integer matrix, species in rows, no empty rows
#	also valid for other data with the same frequencies of species
.predstride.tables <- function (x) {
	n <- ncol(x)
	g <- length(.predstride.grid)
	total <- as.integer(rowSums(x))
	frq <- sort(unique(total))
	r <- .Fortran(F_prdtab,
		numplt = n,
		numgrd = g,
		grid = .predstride.grid,
		numfrq = length(frq),
		frq = frq,
		tabprs = double(g * (n + 1) * length(frq)),
		tababs = double(g * (n + 1) * length(frq)),
		tabnum = matrix(0, g, n + 1))[c("tabprs", "tababs", "tabnum")]
	return(c(r, list(total = total, index = match(total, frq))))
}

#	optimised partitions for k partitions, a series of integers
#	tab: value of .predstride.tables(x)
#	start: optional partition into k[1] partitions
.predstride.path <- function (x, k, tab, start = NULL, back = FALSE) {
	if (any(rowSums(x) != tab$total)) stop("tables do not match frequencies of species")
	n <- ncol(x)
	#	Bray-Curtis dissimilarity of presence/absence
	o <- .Call(F_prdovl, x)
	d <- structure(o$dis, Size = n, Diag = FALSE, Upper = FALSE, class = "dist")
	h <- cutree(hclust(d, method = "ward.D2"), k = k)
	if (!is.null(start)) start <- as.integer(start)

	r <- .Call(F_prdpth, x, min(k), matrix(as.integer(h), nrow = n), start, back,
		tab$tabprs, tab$tababs, tab$tabnum, tab$index, o$ovl)
	return(r)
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

predstride <- function (x, k = 15, nitr = 99, seed = NULL, verbose = interactive(), mc.cores = 1) {

	if (!inherits(x, "Vegsoup")) stop("need object of class Vegsoup")
	if (k < 2) stop("meaningless with k = ", k)
	if (nitr < 1) stop("need at least one iteration")
	if (k > nrow(x) - 1) {
		k <- nrow(x) - 1
		warning("k can't exceed number of plots, set k to nrow(x) - 1")
	}
	if (length(mc.cores) != 1 || is.na(mc.cores) || mc.cores < 1) stop("mc.cores must be a single number of at least 1")
	if (mc.cores > 1 && .Platform$OS.type == "windows") {
		mc.cores <- 1
		warning("more than one core can't be used on Windows, set mc.cores to 1")
	}
	if (!is.null(seed)) set.seed(seed)

	m <- t(as.logical(x))
	storage.mode(m) <- "integer"
	m <- m[rowSums(m) > 0, , drop = FALSE]
	k <- as.integer(k)
	tab <- .predstride.tables(m)

	o <- .predstride.path(m, seq_len(k), tab, back = TRUE)
	gain <- diff(o$score)

	#	gain of random data with one partition less
	#	each data set has its own seed, results don't depend on the number of cores
	seeds <- matrix(sample.int(.Machine$integer.max, nitr * (k - 1)), nrow = nitr)
	state <- get(".Random.seed", envir = globalenv())
	on.exit(assign(".Random.seed", state, envir = globalenv()))
	cycle <- function (s, i) {
		set.seed(s)
		p <- o$part[, i]
		diff(.predstride.path(.curveball(m, p), c(i, i + 1L), tab, p)$score)
	}

	random <- matrix(0, nrow = nitr, ncol = k - 1)
	if (verbose) {
		pb <- txtProgressBar(min = 1, max = k, char = ".", width = 45, style = 3)
		on.exit(close(pb), add = TRUE)
	}
	for (i in seq_len(k - 1)) {
		if (mc.cores > 1) {
			r <- mclapply(seeds[, i], cycle, i = i, mc.cores = mc.cores, mc.set.seed = FALSE)
			#	errors in child processes are no more than warnings
			j <- vapply(r, function (y) is.null(y) || inherits(y, "try-error"), NA)
			if (any(j)) stop("calculation failed: ", r[[which(j)[1]]], call. = FALSE)
			random[, i] <- unlist(r)
		}
		else {
			random[, i] <- vapply(seeds[, i], cycle, 0, i = i)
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
