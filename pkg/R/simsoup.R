#	simulate plots of k groups, the true partition is known
#	coenoflex() simulates gradients, but has no groups

#	smooth random surfaces with mean 0 and variance 1, one in each column
#	The correlation of two points is exp(-(distance / range)^2). Sums of random
#	waves do not need a distance matrix (Rahimi & Recht 2007).
#	xy: coordinates, n: number of surfaces, range: in units of xy
.simsoupSurface <- function (xy, n, range, waves = 100) {
	vapply(seq_len(n), function (h) {
		w <- matrix(rnorm(2 * waves, sd = sqrt(2) / range), nrow = 2)
		a <- xy %*% w + rep(runif(waves, 0, 2 * pi), each = nrow(xy))
		sqrt(2 / waves) * rowSums(cos(a))
	}, numeric(nrow(xy)))
}

#	divide points into areas, each group has the area where its surface is highest
#	Surfaces are raised or lowered until areas match the size of groups.
#	z: surfaces, points in rows and groups in columns, size: of groups
.simsoupAreas <- function (z, size) {
	k <- ncol(z)
	if (k == 1) return(rep(1L, nrow(z)))
	n <- nrow(z) * size / sum(size)
	for (h in 1:100) {
		a <- max.col(z, "first")
		if (all(abs(tabulate(a, k) - n) <= pmax(1, 0.05 * n))) break
		for (g in seq_len(k)) {
			#	raise the surface so that it is the highest one at n[g] points
			d <- do.call(pmax, as.data.frame(z[, -g, drop = FALSE])) - z[, g]
			z[, g] <- z[, g] + mean(sort(d)[pmin(floor(n[g]) + 0:1, nrow(z))])
		}
	}
	return(max.col(z, "first"))
}

#	coordinates of plots in km, a square with a side of length extent
#	group: integer vector, for the other arguments see simsoup()
.simsoupLocation <- function (group, extent, patchiness, range, localities) {
	i <- length(group)
	size <- tabulate(group)
	#	possible locations, many more than needed
	n <- max(20 * i, 1000)
	xy <- matrix(runif(2 * n, 0, extent), ncol = 2)
	if (localities > 0) {
		m <- matrix(runif(2 * localities, 0, extent), ncol = 2)
		xy <- m[sample.int(localities, n, replace = TRUE), , drop = FALSE] +
			rnorm(2 * n, sd = extent / 200)
		#	reflect at the border
		xy <- extent - abs(extent - abs(xy))
	}
	follow <- runif(i) < patchiness
	r <- integer(i)
	if (any(follow)) {
		a <- .simsoupAreas(.simsoupSurface(xy, length(size), range), size)
		for (g in unique(group[follow])) {
			h <- which(follow & group == g)
			s <- which(a == g)
			#	only if areas could not be adjusted
			if (length(s) < length(h)) s <- c(s, setdiff(seq_len(n), c(s, r)))[seq_along(h)]
			r[h] <- s[sample.int(length(s), length(h))]
		}
	}
	if (any(!follow)) {
		s <- setdiff(seq_len(n), r)
		r[!follow] <- s[sample.int(length(s), sum(!follow))]
	}
	return(xy[r, , drop = FALSE])
}

simsoup <- function (i = 100, j = 250, k = 4, size, separation = 0.25, richness = 0, gradient = 0, extent = 0, patchiness = 0, range = extent / 5, localities = 0, flora = 0, seed = NULL) {

	number <- function (x, min = 0, max = Inf) {
		is.numeric(x) && length(x) == 1 && is.finite(x) && x >= min && x <= max
	}
	if (missing(size)) {
		if (!number(i, 1) || !number(k, 1)) stop("i and k must be positive numbers", call. = FALSE)
		i <- as.integer(i)
		k <- as.integer(k)
		if (k > i) stop("k can't exceed the number of plots", call. = FALSE)
		#	as equal as possible
		size <- i %/% k + (seq_len(k) <= i %% k)
	} else {
		if (!is.numeric(size) || length(size) < 1 || anyNA(size) || any(size < 1))
			stop("size must give the number of plots of each group", call. = FALSE)
		size <- as.integer(size)
		if (!missing(k) && k != length(size)) stop("k and length of size must match", call. = FALSE)
		if (!missing(i) && i != sum(size)) stop("i and sum of size must match", call. = FALSE)
		k <- length(size)
		i <- sum(size)
	}
	if (!number(j, 2)) stop("need at least two species", call. = FALSE)
	if (!number(separation, 0, 1)) stop("separation must be between 0 and 1", call. = FALSE)
	if (k > 1 && separation == 0) stop("groups are the same if separation is 0, use k = 1", call. = FALSE)
	if (!number(richness)) stop("richness must not be negative", call. = FALSE)
	if (!number(gradient)) stop("gradient must not be negative", call. = FALSE)
	j <- as.integer(j)
	if (!number(extent, 0, 1000)) stop("extent must be between 0 and 1000 km", call. = FALSE)
	if (!number(patchiness, 0, 1)) stop("patchiness must be between 0 and 1", call. = FALSE)
	if (!number(localities)) stop("localities must not be negative", call. = FALSE)
	if (!number(flora)) stop("flora must not be negative", call. = FALSE)
	localities <- as.integer(localities)
	if (extent == 0) {
		if (patchiness > 0 || localities > 0 || flora > 0)
			stop("patchiness, localities and flora need an extent greater than 0", call. = FALSE)
	} else {
		if (!number(range) || range == 0) stop("range must be positive", call. = FALSE)
	}

	if (!is.null(seed)) set.seed(seed)

	#	probability of occurrence, many rare and few frequent species
	probability <- function (n) rbeta(n, 0.35, 2)
	group <- rep(seq_len(k), size)
	p <- matrix(probability(j), nrow = k, ncol = j, byrow = TRUE)
	#	each group has its own values for some of the species
	if (k > 1) {
		n <- max(1, round(separation * j))
		for (g in seq_len(k)) p[g, sample.int(j, n)] <- probability(n)
	}
	p <- qlogis(pmin(pmax(p, 0.002), 0.98))[group, , drop = FALSE]
	
	#	continuous gradient independent of groups
	if (gradient > 0) {
		position <- rnorm(i)
		p <- p + outer(position, rnorm(j, sd = gradient))
	}
	#	cover increases with frequency, species differ otherwise
	cover <- log(3) + 0.4 * p + rep(rnorm(j, sd = 0.7), each = i)
	#	species poor and rich plots
	if (richness > 0) p <- p + rnorm(i, sd = richness)
	u <- matrix(runif(i * j), nrow = i)
	#	regional distribution of species, independent of groups
	if (flora > 0) {
		xy <- .simsoupLocation(group, extent, patchiness, range, localities)
		f <- .simsoupSurface(xy, j, range) * rep(rnorm(j, sd = flora), each = i)
		p <- p + f
		cover <- cover + 0.4 * f
	}
	X <- u < plogis(p)
	#	empty plots get their most probable species
	for (h in which(rowSums(X) == 0)) X[h, which.max(p[h, ])] <- TRUE

	ij <- which(t(X), arr.ind = TRUE) # species, plot
	cover <- cover[ij[, 2:1, drop = FALSE]] + rnorm(nrow(ij), sd = 0.7)
	cover <- round(pmin(pmax(exp(cover), 0.1), 100), 1)

	#	meaningful names
	label <- function (prefix, n) paste0(prefix, formatC(seq_len(n), width = nchar(n), flag = "0", format = "d"))
	plot <- label("plt", i)
	abbr <- label("spc", j)
	taxon <- label("Species ", j)
	present <- colSums(X) > 0

	Y <- data.frame(plot = plot, group = group)
	if (gradient > 0) Y$gradient <- round(position, 3)
	
	x <- list(
		species(data.frame(plot = plot[ij[, 2]], abbr = abbr[ij[, 1]],
			layer = "0l", cov = as.character(cover), stringsAsFactors = FALSE)),
		stackSites(Y),
		taxonomy(cbind(abbr, taxon)[present, , drop = FALSE]),
		coverscale = "percentage")
	if (extent > 0) {
		#	last, species are then the same as without location
		if (flora == 0) xy <- .simsoupLocation(group, extent, patchiness, range, localities)
		#	somewhere in the Eastern Alps
		pt <- .pointsGeometry(xy - extent / 2,
			"+proj=laea +lat_0=47.5 +lon_0=13 +datum=WGS84 +units=km")
		pt <- st_transform(pt, 4326)
		x$sp.points <- st_sf(plot = plot, geometry = pt)
	}
	r <- do.call(Vegsoup, x)
	r <- VegsoupPartition(r, clustering = group)

	return(r)
}
