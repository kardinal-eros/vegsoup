#	combine partitions of several methods and several definitions of dissimilarity
#	to a joint one, the agreement of partitions guides the choice of k
#	Strehl, A. and Ghosh, J. (2002) Journal of Machine Learning Research 3:583-617

#	alternatives for one of the settings, "none" and NULL mean that nothing is applied
#	each is a character vector, because methods can be combined
.consensusOptions <- function (value, current) {
	if (is.null(value)) value <- list(NULL)
	r <- lapply(as.list(value), function (i) {
		if (is.null(i) || identical(as.vector(i), "none")) return(character(0))
		if (!is.character(i) || anyNA(i) || any(i == "none"))
			stop("alternatives of vegtrans, decostand and vegdist must be names of methods", call. = FALSE)
		as.vector(i)
	})
	return(r)
}

#	matrix and dissimilarities for each combination of vegtrans, decostand and vegdist
#	combinations that result in the same dissimilarities are used only once, if unique is TRUE
.consensusSettings <- function (x, vegtrans, decostand, vegdist, unique = TRUE) {
	label <- function (i) if (length(i) == 0) "none" else paste(i, collapse = " ")
	g <- expand.grid(vegtrans = seq_along(vegtrans), decostand = seq_along(decostand),
		vegdist = seq_along(vegdist))
	r <- list()
	for (i in seq_len(nrow(g))) {
		tr <- vegtrans[[g$vegtrans[i]]]
		st <- decostand[[g$decostand[i]]]
		di <- vegdist[[g$vegdist[i]]]
		vegsoup::vegtrans(x) <- if (length(tr) == 0) NULL else tr
		vegsoup::decostand(x) <- if (length(st) == 0) NULL else st
		vegsoup::vegdist(x) <- di
		X <- as.matrix(x)
		Xd <- suppressWarnings(vegsoup::as.dist(x))
		s <- c(vegtrans = label(tr), decostand = label(st), vegdist = x@dist)
		if (any(!is.finite(Xd)))
			stop("dissimilarities are not defined for ", .consensusLabel(s), call. = FALSE)
		if (any(Xd < 0))
			stop("negative dissimilarities for ", .consensusLabel(s), call. = FALSE)
		same <- vapply(r, function (y) isTRUE(all.equal(as.vector(y$Xd), as.vector(Xd))), NA)
		if (!unique || !any(same)) r <- c(r, list(list(object = x, X = X, Xd = Xd, setting = s)))
	}
	return(r)
}

.consensusLabel <- function (x) {
	x <- unname(x)
	paste(c(x[1:2][x[1:2] != "none"], x[3]), collapse = ", ")
}

#	adjusted Rand index for all pairs of partitions, one partition in each column
.randMatrix <- function (P) {
	n <- ncol(P)
	k <- apply(P, 2, max)
	Z <- do.call("cbind", lapply(seq_len(n), function (i) outer(P[, i], seq_len(k[i]), "==") + 0))
	f <- rep(seq_len(n), k)
	#	pairs of plots together in both partitions
	n2 <- crossprod(Z)
	pairs <- rowsum(t(rowsum(n2 * (n2 - 1) / 2, f)), f)
	a <- diag(pairs)
	e <- outer(a, a) / choose(nrow(P), 2)
	m <- outer(a, a, "+") / 2
	r <- (pairs - e) / (m - e)
	r[m == e] <- 1
	dimnames(r) <- list(colnames(P), colnames(P))
	return(r)
}

#	proportion of partitions in which two plots are together
.coassociation <- function (P) {
	r <- matrix(0, nrow(P), nrow(P))
	for (i in seq_len(ncol(P))) r <- r + outer(P[, i], P[, i], "==")
	return(r / ncol(P))
}

consensus <- function (x, k = 15, method = c("ward", "flexible", "pam", "kmeans", "wards", "fanny", "FCM", "KM", "optpart"), optimize = c("optsil", "remos", "optpred"), vegtrans = vegsoup::vegtrans(x), decostand = vegsoup::decostand(x), vegdist = vegsoup::vegdist(x), nitr = 99, seed = NULL, verbose = interactive()) {

	if (!inherits(x, "Vegsoup")) stop("need object of class Vegsoup")
	if (nrow(x) < 4) stop("need at least four plots")
	if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 2) stop("k must be a single number of at least 2")
	k <- as.integer(k)
	if (k > nrow(x) - 1) {
		k <- nrow(x) - 1L
		warning("k can't exceed number of plots, set k to nrow(x) - 1")
	}
	if (!is.numeric(nitr) || length(nitr) != 1 || is.na(nitr) || nitr < 0) stop("nitr must be a single number, not negative")
	method <- unique(match.arg(method, several.ok = TRUE))
	OPTIMIZE <- c("optsil", "remos", "optpred", "opttdv")
	if (length(optimize) == 0 || identical(optimize, "none")) {
		optimize <- character(0)
	} else {
		optimize <- unique(match.arg(optimize, OPTIMIZE, several.ok = TRUE))
	}
	#	the defaults are the settings of the object, a single alternative
	#	although they may consist of several steps
	vegtrans <- if (missing(vegtrans)) list(.vegtrans(x)) else vegtrans
	decostand <- if (missing(decostand)) list(vegsoup::decostand(x)) else decostand
	vegtrans <- .consensusOptions(vegtrans)
	decostand <- .consensusOptions(decostand)
	vegdist <- .consensusOptions(vegdist)
	if (length(vegtrans) == 0 || length(decostand) == 0 || length(vegdist) == 0 || any(lengths(vegdist) != 1))
		stop("vegtrans, decostand and vegdist need at least one alternative")

	#	a partition has no meaning here and would be recomputed
	x <- as(x, "Vegsoup")
	settings <- .consensusSettings(x, vegtrans, decostand, vegdist)
	labels <- vapply(settings, function (y) .consensusLabel(y$setting), "")
	pa <- as.logical(x)

	members <- expand.grid(optimize = c("none", optimize), method = method,
		setting = labels, stringsAsFactors = FALSE)[, 3:1]
	if (nrow(members) < 2) stop("need at least two partitions to compare")

	if (!is.null(seed)) set.seed(seed)

	steps <- (k - 1) * length(settings)
	if (verbose) {
		pb <- txtProgressBar(min = 0, max = steps, char = ".", width = 45, style = 3)
		on.exit(close(pb))
	}

	part <- vector("list", length = k - 1)
	names(part) <- 2:k
	failed <- character(0)
	for (i in seq_len(k - 1)) {
		P <- matrix(NA_integer_, nrow(x), nrow(members), dimnames = list(rownames(x), NULL))
		h <- 0
		for (s in seq_along(settings)) {
			y <- settings[[s]]
			for (m in method) {
				p <- try(suppressWarnings(partitioning(.VegsoupPartition(y$object, k = i + 1L, method = m, X = y$X, Xd = y$Xd))), silent = TRUE)
				j <- h + seq_len(length(optimize) + 1)
				h <- max(j)
				if (inherits(p, "try-error")) {
					failed <- c(failed, paste0(m, " (", labels[s], ")"))
					next
				}
				p <- as.integer(factor(p))
				P[, j[1]] <- p
				if (max(p) < 2) next
				for (o in seq_along(optimize)) {
					q <- switch(optimize[o],
						optsil = .optsil(p, y$Xd),
						remos = .remos(y$Xd, p),
						optpred = .optpred(pa, p),
						opttdv = .opttdv(pa, p))$clustering
					P[, j[o + 1]] <- as.integer(factor(q))
				}
			}
			if (verbose) setTxtProgressBar(pb, (i - 1) * length(settings) + s)
		}
		part[[i]] <- P
	}
	if (length(failed) > 0) {
		n <- table(failed)
		warning("no result for some numbers of partitions: ",
			paste0(names(n), " ", n, "x", collapse = ", "), call. = FALSE)
	}

	#	agreement and joint partition for each k
	mean.lower <- function (r) mean(r[lower.tri(r)])
	agreement <- numeric(k - 1)
	within <- matrix(NA_real_, k - 1, length(settings), dimnames = list(2:k, labels))
	between <- rep(NA_real_, k - 1)
	to <- matrix(NA_real_, nrow(members), k - 1, dimnames = list(NULL, 2:k))
	joint <- matrix(1L, nrow(x), k, dimnames = list(rownames(x), 1:k))
	for (i in seq_len(k - 1)) {
		ok <- which(!is.na(part[[i]][1, ]))
		P <- part[[i]][, ok, drop = FALSE]
		f <- factor(members$setting[ok], levels = labels)
		if (ncol(P) < 2) stop("less than two partitions for k = ", i + 1)
		p <- cutree(hclust(as.dist(1 - .coassociation(P)), method = "average"), k = i + 1)
		joint[, i + 1] <- p
		r <- .randMatrix(cbind(P, p))
		to[ok, i] <- r[seq_along(ok), length(ok) + 1]
		r <- r[seq_along(ok), seq_along(ok), drop = FALSE]
		agreement[i] <- mean.lower(r)
		if (length(settings) > 1) {
			for (s in seq_along(labels)) {
				j <- which(f == labels[s])
				if (length(j) > 1) within[i, s] <- mean.lower(r[j, j])
			}
			between[i] <- mean(r[outer(f, f, "!=")])
		}
	}

	#	no evidence for further partitions
	limit <- NA_integer_
	if (nitr > 0) {
		n <- min(k + 1L, nrow(x) - 1L)
		p <- predstride(x, k = n, nitr = nitr, verbose = FALSE)$gain$p.value
		#	k itself if all partitions are better than random
		limit <- if (any(p > 0.05)) which(p > 0.05)[1] else k
		limit <- min(limit, k)
	}
	i <- if (is.na(limit)) 2:k else seq_len(limit)[-1]
	best <- if (length(i) == 0) 1L else i[which.max(agreement[i - 1])]

	r <- list(k = best, limit = limit,
		agreement = data.frame(k = 2:k, agreement = agreement),
		within = within, between = between,
		members = members, rand = to,
		partitioning = joint, partitions = part, nitr = nitr)
	class(r) <- "consensus"
	return(r)
}

print.consensus <- function (x, digits = 2, ...) {
	n <- vapply(x$partitions, function (y) sum(!is.na(y[1, ])), 1)
	n <- if (min(n) == max(n)) max(n) else paste(min(n), "to", max(n))
	cat("agreement of", n, "partitions for each number of partitions k\n\n")
	r <- x$agreement
	if (ncol(x$within) > 1) {
		w <- x$within
		colnames(w) <- letters[seq_len(ncol(w))]
		if (ncol(w) > 26) colnames(w) <- seq_len(ncol(w))
		r <- cbind(r, w)
	}
	r[-1] <- round(r[-1], digits)
	print(r, row.names = FALSE, ...)
	if (ncol(x$within) > 1) {
		cat("\nwithin settings\n")
		cat(paste0("  ", colnames(w), ": ", colnames(x$within), "\n"), sep = "")
	}
	cat("\n")
	if (is.na(x$limit)) {
		cat("no upper limit calculated\n")
	} else if (x$limit == 1) {
		cat("no evidence for any groups\n")
	} else {
		cat("upper limit according to predstride: ", x$limit,
			if (x$limit == max(x$agreement$k)) " or more", "\n", sep = "")
	}
	if (x$k > 1) cat("best agreement: k = ", x$k, "\n", sep = "")
	invisible(x)
}

#	which methods and settings deviate from the joint partition
summary.consensus <- function (object, k = object$k, ...) {
	if (length(k) != 1 || !any(k == object$agreement$k)) stop("k must be one of ", paste(range(object$agreement$k), collapse = " to "))
	r <- object$rand[, as.character(k)]
	f <- function (i) sort(tapply(r, object$members[[i]], mean, na.rm = TRUE), decreasing = TRUE)
	r <- list(k = k, size = table(object$partitioning[, k], dnn = NULL),
		method = f("method"), optimize = f("optimize"), setting = f("setting"))
	class(r) <- "summary.consensus"
	return(r)
}

print.summary.consensus <- function (x, digits = 2, ...) {
	cat("joint partition for k = ", x$k, ", number of plots\n", sep = "")
	print(x$size)
	cat("\nagreement with the joint partition, mean values\n")
	for (i in c("method", "optimize", "setting")) {
		if (length(x[[i]]) > 1) {
			cat("\n", i, "\n", sep = "")
			print(data.frame(rand = round(as.vector(x[[i]]), digits), row.names = names(x[[i]])))
		}
	}
	invisible(x)
}

plot.consensus <- function (x, xlab = "Number of partitions", ylab = "Agreement of partitions", ylim, col, legend = TRUE, ...) {
	k <- x$agreement$k
	w <- x$within
	s <- ncol(w) > 1
	if (missing(ylim)) {
		ylim <- range(c(x$agreement$agreement, if (s) w), na.rm = TRUE)
		#	space for the legend
		if (s && legend) ylim[2] <- ylim[2] + diff(ylim) * 0.06 * (ceiling((ncol(w) + 1) / 2) + 1)
	}
	if (missing(col)) col <- hcl.colors(ncol(w), "Dark 3")
	plot(k, x$agreement$agreement, type = "n", ylim = ylim, xlab = xlab, ylab = ylab, ...)
	if (!is.na(x$limit)) abline(v = x$limit, lty = 2)
	if (s) matlines(k, w, lty = 1, col = col)
	lines(k, x$agreement$agreement, lwd = 2)
	points(k, x$agreement$agreement, pch = ifelse(k == x$k, 19, 21), bg = "white")
	if (s && legend) legend("top", bty = "n", cex = 0.8, ncol = 2,
		legend = c("all settings", colnames(w)), col = c("black", rep_len(col, ncol(w))), lty = 1, lwd = c(2, rep(1, ncol(w))))
	invisible(x)
}
