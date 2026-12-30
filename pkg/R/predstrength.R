#	Prediction strength, are the partitions of one half of the plots found again
#	if the plots are assigned to the partitions of the other half?
#	Tibshirani, R. and Walther, G. (2005) Cluster validation by prediction strength.
#	Journal of Computational and Graphical Statistics 14:511-528

#	share of the other plots in the partition of a plot that are also together with it
#	in the second grouping, NA for partitions of a single plot
#	p, q: groups of the same plots, by clustering and by assignment
.predstrength <- function (p, q) {
	x <- table(p, q)
	p <- as.character(p)
	n <- as.vector(rowSums(x)[p])
	r <- (x[cbind(p, as.character(q))] - 1) / (n - 1)
	r[n == 1] <- NA
	return(r)
}

#	value of the worst partition, partitions of a single plot are ignored
.predstrengthMin <- function (s, p) {
	min(tapply(s, p, mean), na.rm = TRUE)
}

#	strength of a series of partitions for repeated divisions of plots into halves,
#	common to predstrength() and predregion()
#	split: function of the iteration, returns a list of two integer vectors of plots
.predstrengthHalves <- function (x, k, nitr, method, split, verbose, ...) {
	n <- nrow(x)
	if (class(x) != "Vegsoup") x <- as(x, "Vegsoup")
	X <- as.matrix(x)
	#	kmeans does not use the dissimilarities of the object
	Xd <- if (identical(method, "kmeans")) stats::dist(X) else as.dist(x)
	D <- as.matrix(Xd)

	ps <- rand <- matrix(1, nrow = nitr, ncol = k)
	plots <- count <- matrix(0, nrow = n, ncol = k, dimnames = list(rownames(x), seq_len(k)))

	if (verbose) {
		pb <- txtProgressBar(min = 0, max = nitr, char = ".", width = 45, style = 3)
		on.exit(close(pb))
	}
	for (i in seq_len(nitr)) {
		h <- split(i)
		y <- lapply(h, function (h) x[h, ])
		for (j in 2:k) {
			p <- lapply(1:2, function (g) {
				r <- partitioning(.VegsoupPartition(y[[g]], k = j, method = method,
					X = X[h[[g]], , drop = FALSE], Xd = as.dist(D[h[[g]], h[[g]]]), ...))
				if (length(r) != length(h[[g]])) stop("method must not drop plots", call. = FALSE)
				as.integer(factor(r))
			})
			m <- a <- numeric(2)
			#	each half is used to assign the plots of the other one
			for (g in 1:2) {
				o <- h[[3 - g]]
				d <- .predictCentroid(D[c(o, h[[g]]), o], p[[3 - g]])$new
				q <- max.col(-d, ties.method = "first")
				r <- .predstrength(p[[g]], q)
				m[g] <- .predstrengthMin(r, p[[g]])
				a[g] <- .rand(table(p[[g]], q))
				ok <- !is.na(r)
				plots[h[[g]][ok], j] <- plots[h[[g]][ok], j] + r[ok]
				count[h[[g]][ok], j] <- count[h[[g]][ok], j] + 1
			}
			ps[i, j] <- mean(m)
			rand[i, j] <- mean(a)
		}
		if (verbose) setTxtProgressBar(pb, i)
	}
	plots <- plots / count
	plots[count == 0] <- NA
	plots[, 1] <- 1
	return(list(iterations = ps, plots = plots, rand = rand))
}

#	arguments common to both functions
.predstrengthArgs <- function (x, k, nitr, method, cutoff) {
	number <- function (x, min) is.numeric(x) && length(x) == 1 && is.finite(x) && x >= min

	if (!inherits(x, "Vegsoup")) stop("need object of class Vegsoup", call. = FALSE)
	if (!number(k, 2)) stop("k must be a single number of at least 2", call. = FALSE)
	if (!number(nitr, 1)) stop("need at least one iteration", call. = FALSE)
	if (!number(cutoff, 0) || cutoff > 1) stop("cutoff must be between 0 and 1", call. = FALSE)
	if (is.character(method)) {
		method <- match.arg(method, setdiff(eval(formals(.VegsoupPartition)$method), "external"))
	} else {
		if (!is.function(method)) stop("method must be a name or a function", call. = FALSE)
	}
	if (nrow(x) < 6) stop("need at least six plots", call. = FALSE)
	return(method)
}

.predstrengthTable <- function (r) {
	n <- nrow(r$iterations)
	data.frame(k = seq_len(ncol(r$iterations)),
		strength = colMeans(r$iterations),
		se = if (n > 1) apply(r$iterations, 2, sd) / sqrt(n) else NA_real_,
		plots = colMeans(r$plots, na.rm = TRUE))
}

predstrength <- function (x, k = 10, nitr = 50, method = "flexible", cutoff = 0.8, seed = NULL, verbose = interactive(), ...) {

	method <- .predstrengthArgs(x, k, nitr, method, cutoff)
	n <- nrow(x)
	k <- as.integer(k)
	nitr <- as.integer(nitr)
	#	at least one partition must have two plots
	if (k > n %/% 2 - 1) {
		k <- n %/% 2L - 1L
		warning("k is limited by the number of plots in each half, set k to ", k)
	}
	if (!is.null(seed)) set.seed(seed)

	split <- function (i) {
		s <- sample.int(n)
		list(s[seq_len(n %/% 2)], s[-seq_len(n %/% 2)])
	}
	p <- .predstrengthHalves(x, k, nitr, method, split, verbose, ...)

	r <- .predstrengthTable(p)
	r <- list(strength = r, k = max(which(r$strength >= cutoff)),
		plots = p$plots, iterations = p$iterations, cutoff = cutoff, nitr = nitr,
		method = if (is.function(method)) "FUN" else method)
	class(r) <- "predstrength"
	return(r)
}

print.predstrength <- function (x, digits = 3, ...) {
	cat("prediction strength, method ", x$method, ", mean of ", x$nitr, " random splits\n\n", sep = "")
	print(format(x$strength, digits = digits), row.names = FALSE, ...)
	cat("\nlargest k with a strength of at least ", x$cutoff, ": ", x$k, "\n", sep = "")
	invisible(x)
}

plot.predstrength <- function (x, xlab = "Number of partitions", ylab = "Prediction strength", ylim = c(0, 1), ...) {
	s <- x$strength
	plot(s$k, s$strength, type = "n", ylim = ylim, xlab = xlab, ylab = ylab, ...)
	abline(h = x$cutoff, lty = 2)
	lines(s$k, s$plots, col = "grey60")
	lines(s$k, s$strength)
	if (x$nitr > 1) {
		segments(s$k, s$strength - s$se, s$k, s$strength + s$se)
	}
	points(s$k, s$strength, pch = ifelse(s$strength >= x$cutoff, 19, 21), bg = "white")
	legend("topright", bty = "n", inset = 0.02,
		legend = c("worst partition", "mean of plots"),
		lty = 1, col = c("black", "grey60"), pch = c(19, NA))
	invisible(x)
}
