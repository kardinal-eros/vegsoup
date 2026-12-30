#	Prediction strength across regions, are partitions found again in other regions?
#	As predstrength(), but plots of the same region always belong to the same half.
#	Nearby plots are often similar, random halves share them and look more alike.

#	divide regions at random into halves with about the same number of plots
#	region: integer vector, 1 to the number of regions
.predregionSplit <- function (region) {
	n <- tabulate(region)
	h <- integer(length(n))
	s <- c(0, 0)
	for (i in sample.int(length(n))) {
		#	the smaller half gets the next region
		j <- if (s[1] == s[2]) sample.int(2, 1) else which.min(s)
		h[i] <- j
		s[j] <- s[j] + n[i]
	}
	return(list(which(h[region] == 1), which(h[region] == 2)))
}

#	quadratic cells, the origin of the grid is random
#	xy: coordinates, size: length of the cells in the same unit
.predregionCells <- function (xy, size) {
	o <- runif(2, 0, size)
	i <- floor(sweep(xy, 2, o) / size)
	return(as.integer(factor(paste(i[, 1], i[, 2]))))
}

#	coordinates in km, equal area projection centred on the plots
.predregionCoordinates <- function (x) {
	pt <- .geometry(x)
	if (is.na(st_crs(pt))) {
		stop("coordinate reference system is missing, use proj4string(x) <- value ",
			"or argument region", call. = FALSE)
	}
	pt <- st_transform(pt, 4326)
	m <- colMeans(st_coordinates(pt)[, 1:2, drop = FALSE])
	pt <- st_transform(pt, sprintf("+proj=laea +lat_0=%.4f +lon_0=%.4f +datum=WGS84 +units=km", m[2], m[1]))
	return(unname(st_coordinates(pt)[, 1:2, drop = FALSE]))
}

predregion <- function (x, k = 10, region, size = 20, nitr = 50, method = "flexible", cutoff = 0.8, seed = NULL, verbose = interactive(), ...) {

	method <- .predstrengthArgs(x, k, nitr, method, cutoff)
	k <- as.integer(k)
	nitr <- as.integer(nitr)

	if (missing(region) || is.null(region)) {
		if (!is.numeric(size) || length(size) != 1 || !is.finite(size) || size <= 0)
			stop("size must be a single positive number")
		i <- .located(x)
		if (any(!i)) x <- x[i, ]
		if (nrow(x) < 6) stop("need at least six plots")
		xy <- .predregionCoordinates(x)
		cells <- function () .predregionCells(xy, size)
	} else {
		#	name of a variable of the sites data
		if (is.character(region) && length(region) == 1) {
			if (!any(names(x) == region)) stop("there is no variable ", region, " in sites(x)")
			region <- sites(x)[[region]]
		}
		if (length(region) != nrow(x)) stop("length of region and number of plots must match")
		if (anyNA(region)) stop("region must not have missing values")
		region <- as.integer(factor(region))
		cells <- function () region
		size <- NA_real_
	}

	if (!is.null(seed)) set.seed(seed)
	#	halves of all iterations, to know the smallest one
	n <- integer(nitr)
	h <- vector("list", nitr)
	for (i in seq_len(nitr)) {
		r <- cells()
		n[i] <- max(r)
		if (n[i] < 4) stop("need at least four regions", if (!is.na(size)) ", use a smaller size")
		h[[i]] <- .predregionSplit(r)
	}
	m <- min(lengths(unlist(h, recursive = FALSE)))
	if (m < 3) stop("too few plots outside the largest region")
	if (m < nrow(x) / 4) {
		warning("regions are of very different size, the smallest half has only ", m,
			" of ", nrow(x), " plots", call. = FALSE)
	}
	if (k > m - 1) {
		k <- m - 1L
		warning("k is limited by the number of plots in each half, set k to ", k)
	}
	p <- .predstrengthHalves(x, k, nitr, method, function (i) h[[i]], verbose, ...)

	r <- .predstrengthTable(p)
	#	The strength does not notice if all plots of a half are assigned to the same
	#	partition, this is what happens if a partition is missing in the other regions.
	#	Then the Rand index is close to zero.
	r$rand <- colMeans(p$rand)
	r <- list(strength = r, k = max(which(r$strength >= cutoff & r$rand >= cutoff)),
		plots = p$plots, iterations = p$iterations, cutoff = cutoff, nitr = nitr,
		method = if (is.function(method)) "FUN" else method,
		regions = mean(n), size = size)
	class(r) <- "predregion"
	return(r)
}

print.predregion <- function (x, digits = 3, ...) {
	cat("prediction strength across regions, method ", x$method, ", mean of ", x$nitr, " random splits\n", sep = "")
	cat(if (is.na(x$size)) paste(x$regions, "regions") else
		paste0("cells of ", x$size, " km, on average ", round(x$regions), " with plots"), "\n\n", sep = "")
	print(format(x$strength, digits = digits), row.names = FALSE, ...)
	cat("\nlargest k with a strength and a Rand index of at least ", x$cutoff, ": ", x$k, "\n", sep = "")
	invisible(x)
}

plot.predregion <- function (x, xlab = "Number of partitions", ylab = "Agreement across regions", ylim = c(min(0, x$strength$rand), 1), ...) {
	s <- x$strength
	plot(s$k, s$strength, type = "n", ylim = ylim, xlab = xlab, ylab = ylab, ...)
	abline(h = x$cutoff, lty = 2)
	lines(s$k, s$rand, col = "grey60")
	lines(s$k, s$strength)
	points(s$k, s$rand, pch = ifelse(s$rand >= x$cutoff, 19, 21), col = "grey60", bg = "white")
	points(s$k, s$strength, pch = ifelse(s$strength >= x$cutoff, 19, 21), bg = "white")
	legend("topright", bty = "n", inset = 0.02,
		legend = c("prediction strength", "adjusted Rand index"),
		lty = 1, col = c("black", "grey60"), pch = 19)
	invisible(x)
}
