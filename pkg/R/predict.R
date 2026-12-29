#	assign plots to the partitions of an existing partitioning

#	The functions below return how far plots are from partitions, low values are good:
#	own: plots of the partitioning (rows) and partitions (columns), a plot is left out
#		from its own partition, thus NA for partitions of a single plot
#	new: the same for new plots, NULL if there are none

#	squared distances to the centroids of partitions in the space of principal
#	coordinates, calculated from dissimilarities (De Caceres et al. 2010)
#	d: dissimilarities as matrix, plots of the partitioning come first
#	p: integer vector of partitions, 1 to k
.predictCentroid <- function (d, p) {
	n <- length(p)
	m <- tabulate(p)
	d <- d[, seq_len(n), drop = FALSE]^2
	#	sums of squared dissimilarities to the plots of a partition
	s <- t(rowsum(t(d), p, reorder = TRUE))
	own <- s[seq_len(n), , drop = FALSE]
	new <- s[-seq_len(n), , drop = FALSE]
	i <- cbind(seq_len(n), p)
	#	and within partitions
	w <- as.vector(rowsum(own[i], p, reorder = TRUE))

	f <- function (x) sweep(sweep(x, 2, m, "/"), 2, w / (2 * m^2))
	r <- f(own)
	m1 <- m[p] - 1
	r[i] <- ifelse(m1 > 0, own[i] / m1 - (w[p] - 2 * own[i]) / (2 * m1^2), NA)
	return(list(own = r, new = f(new)))
}

#	negative log-likelihood of species lists, see optpred
#	x, y: presence/absence matrices with the same species, plots in rows
.predictSpecies <- function (x, p, y) {
	n <- nrow(x)
	m <- tabulate(p)
	a <- .optpred(x, p, maxitr = 0)$shrink
	#	species in rows
	cnt <- t(rowsum(x, p, reorder = TRUE))
	tot <- colSums(x)
	den <- rep(m + a, each = ncol(x))

	f <- function (y, one, zero) y %*% log(one) + (1 - y) %*% log(1 - zero)
	q <- a * (tot + 0.5) / (n + 1)
	new <- f(y, (cnt + q) / den, (cnt + q) / den)
	#	frequencies in the data set without the plot itself, limits (pmin, pmax) avoid
	#	invalid logarithms of species that are present in no plot or in all plots
	one <- a * (tot - 0.5) / n
	zero <- a * (pmin(tot, n - 1) + 0.5) / n
	own <- f(x, (cnt + one) / den, (cnt + zero) / den)
	#	and without the plot in its own partition
	for (j in which(m > 1)) {
		i <- p == j
		den <- m[j] - 1 + a
		own[i, j] <- f(x[i, , drop = FALSE],
			(pmax(cnt[, j] - 1, 0) + one) / den, (pmin(cnt[, j], m[j] - 1) + zero) / den)
	}
	own[cbind(seq_len(n), p)[m[p] == 1, , drop = FALSE]] <- NA
	return(list(own = -own, new = -new))
}

#	share of plots in a partition that are not closer to it than the plot in question
#	x: values of plots, j: their partitions, own, p: as above
#	self: plots are part of the partitioning, plot i belongs to partition p[i]
.predictTypical <- function (x, j, own, p, self) {
	r <- rep(NA_real_, length(x))
	for (i in which(!is.na(j))) {
		v <- own[p == j[i], j[i]]
		if (anyNA(v)) next
		#	differences below eps are rounding errors
		s <- sum(v >= x[i] - 1e-9 * max(1, abs(x[i])))
		r[i] <- if (self && p[i] == j[i]) s / length(v) else (s + 1) / (length(v) + 1)
	}
	return(r)
}

#	species matrix of two objects with all species of both, standardized as the first one
.predictMatrix <- function (x, y) {
	stand <- decostand(x)
	trans <- .vegtrans(x)
	#	methods other than these use more than a single plot
	if (any(!stand %in% c("total", "normalize", "hellinger", "pa", "cap")) ||
		vegdist(x) %in% c("gower", "raup")) {
		warning("decostand or vegdist of the partitioning depend on the whole data set, ",
			"results change with the plots in newdata", call. = FALSE)
	}
	f <- function (x) {
		x <- as(x, "Vegsoup")
		#	the transformation is that of the partitioning, also for y
		x@decostand <- new("decostand", trans = trans,
			method = if (any(stand == "cap")) "cap" else NULL)
		as.numeric(x)
	}
	a <- f(x)
	#	profiles must cover all layers of the partitioning
	y@layers <- .orderLayers(union(layers(x), layers(y)))
	b <- f(y)
	n <- union(colnames(a), colnames(b))
	m <- matrix(0, nrow(a) + nrow(b), length(n),
		dimnames = list(c(rownames(a), rownames(b)), n))
	m[seq_len(nrow(a)), colnames(a)] <- a
	m[nrow(a) + seq_len(nrow(b)), colnames(b)] <- b
	stand <- stand[stand != "cap"]
	if (length(stand) > 0) m <- .standardize(m, stand)
	return(m)
}

#	the same species may have different names, and different species the same abbreviation
.predictTaxa <- function (x, y) {
	a <- taxonomy(taxonomy(x))
	b <- taxonomy(taxonomy(y))
	i <- intersect(a$abbr, b$abbr)
	a <- a$taxon[match(i, a$abbr)]
	b <- b$taxon[match(i, b$abbr)]
	test <- which(a != b)
	if (length(test) > 0) {
		n <- min(length(test), 5)
		warning("taxon names differ for ", length(test), " abbreviations, ",
			"these are treated as the same taxon: ",
			paste0(i[test], " (", a[test], ", ", b[test], ")")[seq_len(n)] |>
				paste(collapse = "; "),
			if (length(test) > n) "; ...", call. = FALSE)
	}
}

predict.VegsoupPartition <- function (object, newdata, method = c("centroid", "species"),
	type = c("table", "values", "partition"), ...) {

	method <- match.arg(method)
	type <- match.arg(type)
	self <- missing(newdata) || is.null(newdata)
	if (self && type == "partition") stop("type \"partition\" needs newdata", call. = FALSE)
	
	x <- as(object, "Vegsoup")
	p <- as.integer(.clustify(partitioning(object)))
	groups <- sort(unique(partitioning(object)))
	stopifnot(length(groups) == max(p))
	
	X <- as.logical(x)
	if (self) {
		plots <- rownames(x)
		unknown <- NULL
	} else {
		if (!inherits(newdata, "Vegsoup")) stop("newdata must be of class Vegsoup", call. = FALSE)
		y <- as(newdata, "Vegsoup")
		plots <- rownames(y)
		.predictTaxa(x, y)
		Y <- as.logical(y)
		known <- intersect(colnames(X), colnames(Y))
		if (length(known) == 0) {
			stop("there are no common species, layers have to be the same", call. = FALSE)
		}
		test <- setdiff(layers(y), layers(x))
		if (length(test) > 0) {
			message("species in layers not used by the partitioning are treated as unknown: ",
				paste(test, collapse = ", "))
		}
		unknown <- rowSums(Y) - rowSums(Y[, known, drop = FALSE])
	}

	if (method == "centroid") {
		if (self) {
			d <- as.dist(x)
		} else {
			if (coverscale(x)@name != coverscale(y)@name && !any(decostand(x) == "pa") && !any(vegtrans(x) == "^0")) {
				warning("cover scales are not the same", call. = FALSE)
			}
			d <- vegan::vegdist(.predictMatrix(x, y), method = vegdist(x))
		}
		r <- .predictCentroid(as.matrix(d), p)
	} else {
		#	unknown species do not tell partitions apart
		Z <- matrix(0L, if (self) 0 else nrow(Y), ncol(X), dimnames = list(NULL, colnames(X)))
		if (!self) Z[, known] <- Y[, known]
		r <- .predictSpecies(X, p, Z)
	}

	own <- r$own
	v <- if (self) own else r$new
	dimnames(v) <- list(plots, groups)
	#	nothing is known about plots without any species in common
	if (!self) v[rowSums(Y) == unknown, ] <- NA

	k <- ncol(v)
	o <- t(apply(v, 1, order)) # NA last
	if (k == 1) o <- t(o)
	o[is.na(v[cbind(seq_len(nrow(v)), o[, 1])]), 1] <- NA
	first <- o[, 1]
	second <- if (k > 1) o[, 2] else rep(NA_integer_, nrow(v))
	i <- seq_len(nrow(v))
	second[is.na(v[cbind(i, second)])] <- NA
	typical <- .predictTypical(v[cbind(i, first)], first, own, p, self)

	#	negative values are possible for semimetric dissimilarities
	v <- if (method == "centroid") sqrt(pmax(v, 0)) else -v
	if (type == "values") return(v)

	if (type == "partition") {
		test <- is.na(first)
		if (any(test)) {
			warning("omit plots without any species of the partitioning: ",
				paste(plots[test], collapse = ", "), call. = FALSE)
		}
		if (all(test)) stop("there are no plots to assign", call. = FALSE)
		#	settings of the partitioning apply
		y <- y[!test, ]
		y@dist <- x@dist
		y@decostand <- x@decostand
		z <- bind(x, y)
		q <- c(partitioning(object), structure(groups[first], names = plots)[!test])
		z <- VegsoupPartition(z, clustering = q[match(rownames(z), names(q))])
		z@labels <- .renumberLabels(object)
		return(z)
	}

	r <- data.frame(partition = groups[first], second = groups[second],
		margin = abs(v[cbind(i, first)] - v[cbind(i, second)]),
		typical = typical, row.names = plots)
	if (!self) r$unknown <- as.integer(unknown)
	return(r)
}
