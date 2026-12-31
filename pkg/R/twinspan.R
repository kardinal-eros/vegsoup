#	two-way indicator species analysis (Hill 1979) and the modified method of
#	Rolecek et al. (2009)
#
#	The Fortran code and the way it is called were taken from package twinspan
#	by Jari Oksanen (MIT license), see src/twinspan.f. Objects of class
#	"twinspan" have the same structure as those of that package, its functions can
#	be used with them. Methods are defined for class "twinspanVegsoup", so that
#	they do not replace those of package twinspan.
#
#	Groups have the numbers of TWINSPAN: 1 are all plots, group i is divided
#	into 2 * i (negative) and 2 * i + 1 (positive).

#	order of items by their class, all classes are raised to the lowest level
.twinorder <- function (class, levmax) {
	order(class * 2^(levmax - floor(log2(class))))
}

#	x: matrix of cover values, plots in rows
#	species: also classify species, needs much memory if levmax is high
.twinspan <- function (x, cutlevels = c(0, 2, 5, 10, 20), groupmin = 5, levmax = 6, indmax = 7, species = TRUE) {

	#	number is a whole number from low to high
	check <- function (number, low, high) {
		is.numeric(number) && length(number) == 1 && !is.na(number) &&
			number >= low && number <= high && number == round(number)
	}
	if (!is.numeric(cutlevels) || !any(length(cutlevels) == 1:9) || any(!is.finite(cutlevels)) ||
		any(cutlevels < 0) || is.unsorted(cutlevels, strictly = TRUE))
		stop("cutlevels must be one to nine increasing numbers, not less than zero", call. = FALSE)
	if (!check(groupmin, 2, Inf)) stop("groupmin must be a whole number of at least 2", call. = FALSE)
	if (!check(levmax, 1, 15)) stop("levmax must be a whole number between 1 and 15", call. = FALSE)
	if (!check(indmax, 1, 15)) stop("indmax must be a whole number between 1 and 15", call. = FALSE)
	if (anyNA(x) || any(x < 0)) stop("cover values must not be missing or negative", call. = FALSE)
	if (max(x, cutlevels) > 1e6) stop("cover values and cutlevels must not exceed 1e6", call. = FALSE)

	#	the Fortran code uses integers, three decimal places are kept
	cuts <- as.integer(1000 * cutlevels + 0.5)
	v <- x
	v[] <- floor(1000 * x + 0.5)
	v[x == 0 | v < cuts[1]] <- NA
	v <- v[, colSums(!is.na(v)) > 0, drop = FALSE]
	empty <- rowSums(!is.na(v)) == 0
	if (any(empty)) {
		stop("plots without species of at least the lowest of cutlevels: ",
			paste(rownames(x)[empty], collapse = ", "), call. = FALSE)
	}
	m <- nrow(v)
	n <- ncol(v)
	nlev <- length(cuts)
	if (m < 2) stop("need at least two plots", call. = FALSE)
	if (n >= 10000) stop("too many species", call. = FALSE)

	#	pairs of species and cover, -1 is the end of a plot
	idat <- unlist(lapply(seq_len(m), function (i) {
		j <- which(!is.na(v[i, ]))
		c(rbind(j, v[i, j]), -1)
	}), use.names = FALSE)
	ndat <- 2 * nlev * length(idat)
	nmax <- max(nlev * max(n, m), 3 * (2^(levmax + 1) - 1))

	#	pseudospecies
	P <- .Fortran(F_pseudo, mm = m, nn = n, nmax = as.integer(nmax), nl = nlev,
		ndat = as.integer(ndat), nspec = as.integer(nmax),
		idat = as.integer(c(idat, integer(ndat - length(idat)))), lcut = cuts,
		jnflag = c(seq_len(n), integer(nmax - n)), jname1 = c(seq_len(n), integer(nmax - n)),
		jnam = integer(nmax), indpot = integer(nmax), iy = integer(nmax))
	nn <- P$nn
	#	limit of the selection of indicators in the Fortran code
	if (nn >= 10000) stop("too many species, use less cutlevels", call. = FALSE)
	level <- P$jnam[seq_len(nn)]
	parent <- P$jnflag[seq_len(nn)]

	#	classification of plots (section 1) or species (section 2)
	classify <- function (m, n, idat, indpot, level, rrwt, ccwt, indmax, section) {
		mmz <- 20L
		mms <- as.integer(indmax + 4)
		ndiv <- 2^levmax - 1
		.Fortran(F_class, mm = m, nn = n, ndat = length(idat), mind = as.integer(indmax),
			mmz = mmz, mms = mms, ix = integer(m), iclass = integer(m),
			iirow = integer(m), iaddr = integer(m), indpot = indpot, indord = rep(1L, n),
			izone = integer(m), iy = integer(n), jjcol = integer(n), idat = idat,
			indsig = integer(mms), ipict = integer(mmz * mms), x = double(m), xx = double(m),
			rtot = double(m), rrwt = as.double(rrwt), rowwgt = double(m), y = double(n),
			yy = double(n), ctot = double(n), ccwt = as.double(ccwt), colwgt = double(n),
			jname1 = seq_len(n), jnam = level, x3 = double(m), x4 = double(m), x5 = double(m),
			lind = rep(1L, 10), inlevmax = as.integer(levmax), inmmin = as.integer(groupmin),
			eig = double(ndiv), indics = integer(max(indmax, 1) * ndiv), limpos = integer(ndiv),
			isec = section)
	}

	#	all pseudospecies have the same weight, package twinspan adds 1e-5 to the
	#	first ones, this decides ties and is needed to get the same groups
	w <- 1 + 1e-5 * (seq_len(nn) <= nlev)
	Q <- classify(m, nn, P$idat, P$indpot[seq_len(nn)], level, rep(1, m), w, indmax, 1L)

	r <- list(call = NULL, cutlevels = cutlevels, levelmax = levmax,
		nspecies = n, nquadrat = m,
		idat = P$idat[seq_len(which(P$idat == -1)[m])],
		quadrat = list(iclass = Q$iclass, eig = Q$eig,
			indicators = matrix(Q$indics, nrow = indmax), positivelimit = Q$limpos,
			labels = rownames(v), indlabels = paste(colnames(v)[parent], level),
			pseudo2species = parent, index = .twinorder(Q$iclass, levmax)),
		species = NULL)
	class(r) <- c("twinspanVegsoup", "twinspan")
	if (!species) return(r)

	#	species are classified by their preference for the groups of plots:
	#	number of pseudospecies in all groups, including those that are divided
	cl <- Q$iclass
	l <- matrix(findInterval(v, cuts), m, n)
	l[is.na(l)] <- 0
	s <- matrix(0, max(cl), n)
	i <- rowsum(l, cl)
	s[as.integer(rownames(i)), ] <- i
	for (i in max(cl):2) s[i %/% 2, ] <- s[i %/% 2, ] + s[i, ]
	tot <- rowSums(s)
	p <- s * (tot[1] - tot) / (tot * (rep(s[1, ], each = nrow(s)) - s) + 1e-7)
	#	groups that do not exist
	p[tot == 0, ] <- 0
	#	three grades of preference for each group
	p <- aperm(array(c(p >= 0.8, p >= 2, p >= 6), c(dim(p), 3)), c(3, 1, 2))
	nc <- as.integer(3 * nrow(s))
	p <- matrix(p, nc, n)
	jdat <- unlist(lapply(seq_len(n), function (j) c(which(p[, j]), -1L)))
	#	repeated multiplication as in package twinspan, rounding errors decide ties
	i <- seq_along(tot)
	w <- tot
	while (any(j <- i < 2^levmax)) {
		w[j] <- sqrt(2) * w[j]
		i[j] <- 2 * i[j]
	}
	w <- c(1, 2, 2) * rep(w, each = 3)
	#	no indicators, their number is zero
	S <- classify(n, nc, as.integer(jdat), seq_len(nc), rep(1L, nc), colSums(l > 0), w, 0L, 2L)

	#	arrange species along the diagonal, reverse their order if it is
	#	negatively correlated with that of plots
	i <- .twinorder(S$iclass, levmax)
	a <- order(r$quadrat$index)
	b <- order(i)
	a <- a - sum(a * rowSums(l)) / sum(l)
	b <- b - sum(b * colSums(l)) / sum(l)
	if (sum(l * outer(a, b)) < 0) i <- rev(i)
	r$species <- list(iclass = S$iclass, eig = S$eig, labels = colnames(v), index = i)
	return(r)
}

#	groups at a level of the hierarchy, groups that end above that level are kept
.twincut <- function (class, level) {
	d <- pmax(floor(log2(class)) - level, 0)
	class %/% 2^d
}

#	order of divisions by heterogeneity of groups (Rolecek et al. 2009)
#	heterogeneity: a function that takes the index of plots of a group
#	k: number of groups to stop at
#	returns divisions, their heterogeneity and the group of each plot
.twinsplit <- function (class, heterogeneity, k = Inf) {
	member <- function (g) which(.twincut(class, floor(log2(g))) == g)
	#	skip divisions that did not separate plots
	#	NA if a group is not divided
	node <- function (g) {
		i <- member(g)
		while (length(i) > 0 && any(class[i] != g)) {
			side <- unique(.twincut(class[i], floor(log2(g)) + 1))
			if (length(side) == 2) return(g)
			g <- side
		}
		return(NA)
	}
	value <- function (g) if (is.na(g)) NA else heterogeneity(member(g))

	group <- rep(1, length(class))
	open <- node(1)
	het <- value(open)
	div <- val <- numeric(0)
	while (length(div) + 1 < k && any(!is.na(open))) {
		i <- which.max(ifelse(is.na(open), -Inf, het))
		g <- open[i]
		div <- c(div, g)
		val <- c(val, het[i])
		for (j in 2 * g + 0:1) group[member(j)] <- j
		new <- c(node(2 * g), node(2 * g + 1))
		open <- c(open[-i], new)
		het <- c(het[-i], value(new[1]), value(new[2]))
	}
	return(list(division = div, heterogeneity = val, group = group))
}

#	presence of pseudospecies, plots in rows
.twinstack <- function (x) {
	i <- x$idat == -1
	r <- matrix(0, x$nquadrat, length(x$quadrat$indlabels))
	r[cbind(cumsum(i)[!i] + 1, x$idat[!i])] <- 1
	return(r)
}

#	functions to compute the heterogeneity of a group of plots
.twinheterogeneity <- function (x, method = c("inertia", "whittaker", "dissimilarity"), Xd) {
	method <- match.arg(method)
	#	the first pseudospecies are the species
	s <- .twinstack(x)
	if (method == "whittaker") s <- s[, seq_len(x$nspecies), drop = FALSE]
	if (method == "dissimilarity") Xd <- as.matrix(Xd)
	switch(method, inertia = function (i) {
		y <- s[i, , drop = FALSE]
		f <- colSums(y)
		y <- y[, f > 0, drop = FALSE]
		f <- f[f > 0]
		#	rare pseudospecies are down-weighted as in the Fortran code
		w <- ifelse(f < length(i) / 5, f / (length(i) / 5) * 0.99 + 0.01, 1)
		y <- y * rep(w, each = nrow(y))
		sum(y^2 / outer(rowSums(y), colSums(y))) - 1
	}, whittaker = function (i) {
		y <- s[i, , drop = FALSE]
		sum(colSums(y) > 0) / mean(rowSums(y)) - 1
	}, dissimilarity = function (i) {
		mean(as.dist(Xd[i, i]))
	})
}

#	partition into k groups, partitions are numbered from left to right
#	x: untransformed cover values
.twinpartition <- function (x, k, Xd, cutlevels = c(0, 2, 5, 10, 20), groupmin = 5, heterogeneity = c("inertia", "whittaker", "dissimilarity"), ...) {
	heterogeneity <- match.arg(heterogeneity)
	#	k groups need no more than k - 1 levels
	r <- .twinspan(x, cutlevels = cutlevels, groupmin = groupmin, levmax = min(k - 1, 15),
		species = FALSE)
	g <- .twinsplit(r$quadrat$iclass, .twinheterogeneity(r, heterogeneity, Xd), k)$group
	n <- length(unique(g))
	if (n < k) {
		warning("method twinspan found only ", n, " instead of ", k,
			" partitions, groups with less than ", groupmin, " plots (groupmin) are not divided",
			call. = FALSE)
	}
	return(match(g, unique(g[.twinorder(g, 15)])))
}

#	exported function
twinspan <- function (x, cutlevels = c(0, 2, 5, 10, 20), groupmin = 5, levmax = 6, indmax = 7) {
	if (!inherits(x, "Vegsoup")) stop("need object of class Vegsoup")
	r <- .twinspan(.cast(x, "numeric"), cutlevels = cutlevels, groupmin = groupmin,
		levmax = levmax, indmax = indmax)
	r$call <- match.call()
	return(r)
}

#	S3 methods
print.twinspanVegsoup <- function (x, ...) {
	cat("TWINSPAN of", x$nquadrat, "plots and", x$nspecies, "species\n")
	cat("cut levels:", x$cutlevels, "\n")
	cat("number of groups\n")
	r <- sapply(c("quadrat", "species"), function (i) {
		sapply(seq_len(x$levelmax), function (l) length(unique(.twincut(x[[i]]$iclass, l))))
	})
	r <- matrix(t(r), nrow = 2,
		dimnames = list(c("  plots", "  species"), paste("level", seq_len(x$levelmax))))
	print(r)
	invisible(x)
}

cut.twinspanVegsoup <- function (x, level = x$levelmax, what = c("quadrat", "species"), ...) {
	what <- match.arg(what)
	r <- .twincut(x[[what]]$iclass, level)
	names(r) <- x[[what]]$labels
	return(r)
}

summary.twinspanVegsoup <- function (object, what = c("quadrat", "species"), level = object$levelmax, ...) {
	what <- match.arg(what)
	x <- object[[what]]
	group <- .twincut(x$iclass, level)
	visit <- function (g, depth) {
		i <- which(.twincut(group, depth) == g)
		if (length(i) == 0) return(invisible())
		cat(strrep("  ", depth), g, ") ", "N=", length(i), sep = "")
		if (all(group[i] == g)) {
			cat(":", x$labels[i], "\n")
			return(invisible())
		}
		cat(", eig=", format(round(x$eig[g], 3), nsmall = 3), sep = "")
		if (what == "quadrat") {
			j <- x$indicators[, g]
			j <- j[j != 0]
			if (length(j) > 0) {
				cat(": ", paste0(ifelse(j > 0, "+", "-"), x$indlabels[abs(j)], collapse = ", "),
					" < ", x$positivelimit[g], sep = "")
			}
		}
		cat("\n")
		visit(2 * g, depth + 1)
		visit(2 * g + 1, depth + 1)
	}
	visit(1, 0)
	invisible(object)
}

#	tree of groups of plots
as.hclust.twinspanVegsoup <- function (x, height = c("level", "heterogeneity"), ...) {
	height <- match.arg(height)
	class <- x$quadrat$iclass
	r <- .twinsplit(class, .twinheterogeneity(x))
	d <- r$division
	if (length(d) == 0) stop("there are no divisions")
	if (height == "level") {
		o <- order(d)
		h <- x$levelmax - floor(log2(d[o]))
	}
	else {
		#	a group can be more heterogeneous than the one it is part of,
		#	but branches must not be reversed
		o <- seq_along(d)
		h <- cummin(r$heterogeneity)
	}
	#	the last division is the first merge
	d <- rev(d[o])
	h <- rev(h)
	leaf <- unique(class[x$quadrat$index])
	merge <- t(sapply(d, function (g) {
		sapply(2 * g + 0:1, function (j) {
			i <- class[.twincut(class, floor(log2(j))) == j]
			if (length(unique(i)) == 1) return(-match(i[1], leaf))
			#	the first division within group j
			k <- d[.twincut(d, floor(log2(j))) == j]
			match(min(k), d)
		})
	}))
	r <- list(merge = matrix(as.integer(merge), ncol = 2), height = h, order = seq_along(leaf),
		labels = paste0(leaf, " (N=", as.vector(table(class)[as.character(leaf)]), ")"),
		method = "twinspan", call = x$call, dist.method = NULL)
	class(r) <- "hclust"
	return(r)
}

plot.twinspanVegsoup <- function (x, height = c("level", "heterogeneity"), main = "TWINSPAN", xlab = "", sub = "", ylab, ...) {
	height <- match.arg(height)
	if (missing(ylab)) ylab <- if (height == "level") "Level" else "Total inertia"
	plot(as.hclust.twinspanVegsoup(x, height), main = main, xlab = xlab, sub = sub, ylab = ylab,
		hang = -1, axes = height == "heterogeneity", ...)
	invisible(x)
}
