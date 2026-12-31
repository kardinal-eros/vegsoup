#	Evaluation by held-out species, do partitions based on a random half of the species
#	predict the other half?

#	adjusted share of squared Bray-Curtis dissimilarities of presence/absence explained by groups
#	y: presence/absence matrix, plots in rows, p: integer vector of partitions
.predspeciesR2 <- function (y, p) {
	n <- nrow(y)
	k <- length(unique(p))
	d <- tcrossprod(y)
	d <- (1 - 2 * d / outer(diag(d), diag(d), "+"))^2
	total <- sum(d) / 2 / n
	within <- sum(vapply(split(seq_len(n), p), function (i) sum(d[i, i]) / 2 / length(i), 0))
	return(1 - (within / (n - k)) / (total / (n - 1)))
}

#	log-likelihood of plots left out in turn, the criterion of .optpred() for a given shrinkage a
.predspeciesLoo <- function (y, p, a) {
	n <- nrow(y)
	x <- rowsum(y, p)
	N <- colSums(y)[col(x)]
	m <- as.vector(rowsum(rep(1, n), p))[row(x)]
	b <- m - 1 + a
	i <- x > 0
	r <- sum(x[i] * log((x[i] - 1 + a * (N[i] - 0.5) / n) / b[i]))
	i <- x < m
	#	rounding must not give negative values
	r <- r + sum((m[i] - x[i]) * log(pmax(1 - (x[i] + a * (N[i] + 0.5) / n) / b[i], 1e-12)))
	return(r)
}

#	gain in log-likelihood by the groups in per cent, compared with frequencies in all other plots
.predspeciesGain <- function (y, p, a) {
	n <- nrow(y)
	N <- colSums(y)
	i <- N[N < n]
	l <- sum(N * log((N - 0.5) / n)) + sum((n - i) * log(1 - (i + 0.5) / n))
	return(100 * (1 - .predspeciesLoo(y, p, a) / l))
}

#	both scores of partition p, x: species used to find p, y: species held out,
#	shrinkage is estimated from x, thus nothing is tuned with y
.predspeciesScore <- function (x, y, p) {
	p <- as.integer(factor(p))
	a <- .optpred(x, p, maxitr = 0)$shrink
	c(r2 = .predspeciesR2(y, p), gain = .predspeciesGain(y, p, a))
}

#	random half of the taxa, all layers of a taxon belong to the same half
#	x: presence/absence matrix, taxon: taxon of each column
#	value: species of the first half, plots that have species in both halves
.predspeciesSplit <- function (x, taxon) {
	u <- unique(taxon)
	h <- taxon %in% base::sample(u, round(length(u) / 2))
	list(species = h,
		plots = rowSums(x[, h, drop = FALSE]) > 0 & rowSums(x[, !h, drop = FALSE]) > 0)
}

#	methods are names, functions, or a list of both
.predspeciesMethods <- function (method) {
	if (is.function(method)) method <- list(FUN = method)
	if (length(method) == 0) stop("need at least one method", call. = FALSE)
	METHODS <- setdiff(eval(formals(.VegsoupPartition)$method), "external")
	r <- lapply(method, function (i) {
		if (is.function(i)) return(i)
		if (!is.character(i)) stop("method must be a name or a function", call. = FALSE)
		match.arg(i, METHODS)
	})
	n <- names(r)
	if (is.null(n)) n <- character(length(r))
	i <- n == ""
	n[i] <- vapply(r[i], function (i) if (is.function(i)) "FUN" else i, "")
	names(r) <- make.unique(n)
	return(r[!duplicated(r)])
}

predspecies <- function (x, k = c(5, 10), method = "flexible", optimize = "none", vegtrans = vegsoup::vegtrans(x), decostand = vegsoup::decostand(x), vegdist = vegsoup::vegdist(x), nitr = 10, seed = NULL, verbose = interactive()) {

	if (!inherits(x, "Vegsoup")) stop("need object of class Vegsoup")
	if (!is.numeric(k) || length(k) == 0 || any(!is.finite(k)) || any(k < 2)) stop("k must be numbers of at least 2")
	k <- sort(unique(as.integer(k)))
	if (!is.numeric(nitr) || length(nitr) != 1 || !is.finite(nitr) || nitr < 1) stop("need at least one iteration")
	nitr <- as.integer(nitr)
	method <- .predspeciesMethods(method)
	OPTIMIZE <- c("none", "optsil", "remos", "optpred", setdiff(.optpredCriteria, "loo"), "opttdv")
	optimize <- unique(match.arg(optimize, OPTIMIZE, several.ok = TRUE))

	#	as for consensus(), the defaults are a single alternative although they may have several steps
	vegtrans <- if (missing(vegtrans)) list(.vegtrans(x)) else vegtrans
	decostand <- if (missing(decostand)) list(vegsoup::decostand(x)) else decostand
	vegtrans <- unique(.consensusOptions(vegtrans))
	decostand <- unique(.consensusOptions(decostand))
	vegdist <- unique(.consensusOptions(vegdist))
	if (length(vegtrans) == 0 || length(decostand) == 0 || length(vegdist) == 0 || any(lengths(vegdist) != 1))
		stop("vegtrans, decostand and vegdist need at least one alternative")

	if (inherits(x, "VegsoupPartition")) {
		message("the partitioning of x is not evaluated, plots are classified anew by a part of the species")
		x <- as(x, "Vegsoup")
	}
	pa <- as.logical(x)
	taxon <- splitAbbr(x)$abbr
	if (length(unique(taxon)) < 2) stop("need at least two species")

	#	splits are drawn first, they are the same for all methods, and for the same seed
	if (!is.null(seed)) set.seed(seed)
	splits <- lapply(seq_len(nitr), function (i) .predspeciesSplit(pa, taxon))
	plots <- vapply(splits, function (i) sum(i$plots), 0)
	if (max(k) > min(plots) - 1)
		stop("k must be less than the number of plots with species in both halves, ", min(plots))

	if (verbose) {
		pb <- txtProgressBar(min = 0, max = nitr, char = ".", width = 45, style = 3)
		on.exit(close(pb))
	}
	r <- list()
	failed <- character(0)
	for (i in seq_len(nitr)) {
		s <- splits[[i]]
		U <- pa[s$plots, s$species, drop = FALSE]
		U <- U[, colSums(U) > 0, drop = FALSE]
		V <- pa[s$plots, !s$species, drop = FALSE]
		V <- V[, colSums(V) > 0, drop = FALSE]
		settings <- .consensusSettings(x[s$plots, s$species], vegtrans, decostand, vegdist, unique = FALSE)
		for (y in settings) for (m in names(method)) for (j in k) {
			p <- try(suppressWarnings(partitioning(.VegsoupPartition(y$object, k = j, method = method[[m]], X = y$X, Xd = y$Xd))), silent = TRUE)
			if (inherits(p, "try-error")) {
				failed <- c(failed, paste0(m, " (", .consensusLabel(y$setting), ")"))
			} else {
				if (length(p) != nrow(U)) stop("method must not drop plots", call. = FALSE)
				p <- as.integer(factor(p))
			}
			for (o in optimize) {
				g <- c(r2 = NA, gain = NA)
				n <- NA_integer_
				if (!inherits(p, "try-error")) {
					q <- if (o == "none" || max(p) < 2) p else switch(o,
						optsil = .optsil(p, y$Xd),
						remos = .remos(y$Xd, p),
						optpred = .optpred(U, p),
						opttdv = .opttdv(U, p),
						#	other criteria of optpred()
						.optpred(U, p, criterion = o))$clustering
					g <- .predspeciesScore(U, V, q)
					n <- as.vector(table(q))
				}
				r[[length(r) + 1]] <- data.frame(split = i, setting = .consensusLabel(y$setting),
					method = m, optimize = o, k = j, r2 = g[["r2"]], gain = g[["gain"]],
					groups = if (anyNA(n)) NA_integer_ else length(n), smallest = min(n))
			}
		}
		if (verbose) setTxtProgressBar(pb, i)
	}
	if (length(failed) > 0) {
		n <- table(failed)
		warning("no result for some splits: ", paste0(names(n), " ", n, "x", collapse = ", "), call. = FALSE)
	}
	r <- list(scores = do.call("rbind", r), plots = plots, nitr = nitr)
	class(r) <- "predspecies"
	return(r)
}

#	means over splits, and differences to one of the combinations within splits
summary.predspecies <- function (object, reference = 1, ...) {
	s <- object$scores
	v <- c("setting", "method", "optimize")
	g <- unique(s[v])
	if (!is.numeric(reference) || length(reference) != 1 || !any(reference == seq_len(nrow(g))))
		stop("reference must be a number between 1 and ", nrow(g))
	id <- match(do.call("paste", c(s[v], sep = "\r")), do.call("paste", c(g, sep = "\r")))
	r <- lapply(sort(unique(s$k)), function (k) {
		#	splits in rows
		f <- function (y) {
			i <- s$k == k
			tapply(y[i], list(s$split[i], factor(id[i], seq_len(nrow(g)))), c)
		}
		a <- f(s$r2)
		b <- f(s$gain)
		d <- a - a[, reference]
		e <- b - b[, reference]
		data.frame(g, k = k, r2 = colMeans(a), gain = colMeans(b),
			r2.diff = colMeans(d), r2.better = colSums(d > 1e-9),
			gain.diff = colMeans(e), gain.better = colSums(e > 1e-9),
			groups = colMeans(f(s$groups)), row.names = NULL)
	})
	r <- list(table = do.call("rbind", r), reference = unlist(g[reference, ]), nitr = object$nitr, plots = object$plots)
	class(r) <- "summary.predspecies"
	return(r)
}

print.summary.predspecies <- function (x, digits = 3, ...) {
	cat("prediction of held-out species, ", if (x$nitr > 1) paste("mean of", x$nitr, "random splits") else "a single random split", "\n\n", sep = "")
	r <- x$table
	one <- vapply(r[c("setting", "method", "optimize")], function (i) length(unique(i)) == 1, NA)
	if (nrow(unique(r[names(one)])) == 1) r <- r[!grepl("diff|better", names(r))]
	r <- r[!names(r) %in% names(one)[one]]
	i <- grepl("^r2$|r2.diff", names(r))
	r[i] <- round(r[i], digits)
	i <- grepl("^gain$|gain.diff|groups", names(r))
	r[i] <- round(r[i], max(digits - 2, 0))
	print(r, row.names = FALSE, ...)
	if (any(one)) cat("\n", paste(names(one)[one], vapply(names(one)[one], function (i) x$table[[i]][1], ""), sep = ": ", collapse = "\n"), "\n", sep = "")
	if (any(grepl("diff", names(r))))
		cat("\ndiff, better: difference to '", paste(x$reference, collapse = ", "),
			"', and number of splits with a higher value\n", sep = "")
	invisible(x)
}

print.predspecies <- function (x, ...) {
	print(summary(x), ...)
	invisible(x)
}
