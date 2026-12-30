#	Location of plots as part of a classification
#	alpha in VegsoupPartition(), argument weight in optpred()

#	distances between plots in km, NA if a plot has no coordinates
.kilometers <- function (x) {
	i <- .located(x)
	r <- matrix(NA_real_, nrow(x), nrow(x))
	if (any(i)) {
		xy <- .predregionCoordinates(if (all(i)) x else x[i, ])
		r[i, i] <- as.matrix(dist(xy))
	}
	return(r)
}

.testRange <- function (range) {
	if (!is.numeric(range) || length(range) != 1 || is.na(range) || range <= 0)
		stop("range must be a single positive number", call. = FALSE)
}

#	mixture of dissimilarities and geographic distances, squares are added, so
#	the criterion of Ward's method is a mixture too (Chavent et al. 2018)
#	Xd: dist object, G: distances in km, alpha: share of location
#	range: if finite distances level off, 63 % of the maximum at range
.mixLocation <- function (Xd, G, alpha, range = Inf) {
	G <- as.dist(G)
	if (anyNA(G)) stop("need coordinates of all plots if alpha is not zero", call. = FALSE)
	if (is.finite(range)) G <- 1 - exp(-G / range)
	if (length(G) != length(Xd)) stop("dissimilarities and plots do not match")
	r <- Xd
	#	both with a maximum of 1
	f <- function (x) if (max(x) > 0) as.vector(x) / max(x) else as.vector(x)
	r[] <- sqrt((1 - alpha) * f(Xd)^2 + alpha * f(G)^2)
	return(r)
}

#	weights of neighbours, about 1 in total for a plot with many neighbours
#	G: distances in km, range: distance where the weight falls to 37 %
.neighbourWeights <- function (G, range) {
	W <- exp(-G / range)
	#	plots without coordinates have no neighbours
	W[is.na(W)] <- 0
	diag(W) <- 0
	s <- 1 + rowSums(W)
	W <- W / sqrt(outer(s, s))
	#	Minus the weight expected without any spatial pattern (as in modularity).
	#	Otherwise a single large partition gains most, and others vanish
	s <- rowSums(W)
	if (sum(s) > 0) W <- W - outer(s, s) / sum(s)
	return(W)
}
