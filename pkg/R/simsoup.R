#	simulate plots of k groups, the true partition is known
#	coenoflex() simulates gradients, but has no groups

simsoup <- function (i = 100, j = 250, k = 4, size, separation = 0.25, richness = 0, gradient = 0, seed = NULL) {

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
	X <- matrix(runif(i * j), nrow = i) < plogis(p)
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
	
	r <- Vegsoup(
		species(data.frame(plot = plot[ij[, 2]], abbr = abbr[ij[, 1]],
			layer = "0l", cov = as.character(cover), stringsAsFactors = FALSE)),
		stackSites(Y),
		taxonomy(cbind(abbr, taxon)[present, , drop = FALSE]),
		coverscale = "percentage")
	r <- VegsoupPartition(r, clustering = group)

	return(r)
}
