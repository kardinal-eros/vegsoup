#	functions of package optpart by David W. Roberts
#	taken from version 3.0-3, GPL (>= 2), https://github.com/cran/optpart
#	Copyright (C) David W. Roberts, adapted for vegsoup
#
#	optpart was archived on CRAN in January 2025. The functions give the same
#	results as those of package optpart, except for two corrected errors:
#	.optindval carries out the best move of each iteration (see
#	src/optindval.f90), .disdiam returns cluster sizes. The Fortran code of .optsil
#	and .optindval was rewritten to be faster (see src/optsil.f90 and
#	src/optindval.f90), .optindval does not return the indicator values of
#	labdsv::indval any more. The functions are not exported and have names with a
#	leading dot, because vegsoup defines S4 generics of the same names.
#	Methods for class 'stride' and 'partition' were left out. The Fortran code
#	is in directory src.

#	convert a clustering to class factor
.clustify <- function (clustering) {
	if (inherits(clustering, c("partana", "partition", "clustering"))) {
		clustering <- factor(clustering$clustering)
	}
	else if (is.character(clustering) || is.numeric(clustering) || is.logical(clustering)) {
		clustering <- factor(clustering)
	}
	else if (!is.factor(clustering)) {
		stop("can not understand passed clustering")
	}
	return(clustering)
}

#	optimal partitioning, x is either the number of clusters, for a random
#	start, or an initial clustering
.optpart <- function (x, dist, maxitr = 100, maxdmu = 1) {
	if (!inherits(dist, "dist")) {
		stop("dist must be an object of class dist")
	}
	if (max(dist) > 1) dist <- dist / max(dist)

	if (is.numeric(x) && length(x) == 1) {
		size <- attr(dist, "Size")
		x <- rep(1:x, ((size - 1)) / x + 1)[1:size]
		x <- sample(x, size, replace = FALSE)
	}
	clustering <- as.integer(.clustify(x))

	simptp <- 1 - as.matrix(dist)
	numplt <- nrow(simptp)
	numclu <- length(table(clustering))

	r <- .Fortran(F_optpart,
			simptp = as.double(simptp),
			simptc = double(numplt * numclu),
			simctc = double(numclu * numclu),
			simrat = double(maxitr),
			cardin = double(numclu),
			numplt = as.integer(numplt),
			numclu = as.integer(numclu),
			musubx = double(numplt * numclu),
			final = double(numplt * numclu),
			clustering = clustering,
			maxdmu = as.double(maxdmu),
			maxitr = as.integer(maxitr),
			numitr = 0L,
			dratio = double(numclu * numclu),
			maxdif = double(numclu * numclu),
			dltamu = double(numclu * numclu),
			pltdif = integer(numclu * numclu))

	out <- list(
		ptc = matrix(r$simptc, ncol = numclu),
		ctc = matrix(r$simctc, ncol = numclu),
		musubx = matrix(r$musubx, nrow = numplt),
		clustering = as.numeric(factor(r$clustering)),
		ratio = r$simrat[1:r$numitr],
		numitr = r$numitr,
		names = attr(dist, "Labels"))
	names(out$clustering) <- attr(dist, "Labels")

	class(out) <- c("partana", "clustering")
	attr(out, "call") <- match.call()
	attr(out, "timestamp") <- date()
	return(out)
}

#	optimise silhouette widths, x as for .optpart
.optsil <- function (x, dist, maxitr = 100) {
	if (!inherits(dist, "dist")) {
		stop("dist must be an object of class dist")
	}
	if (is.numeric(x) && length(x) == 1) {
		x <- sample(1:x, attr(dist, "Size"), replace = TRUE)
	}
	if (max(dist) > 1) dist <- dist / max(dist)

	clustering <- as.integer(.clustify(x))
	numplt <- length(clustering)
	numclu <- max(clustering)

	r <- .Fortran(F_optsil,
			simptp = as.double(1 - as.matrix(dist)),
			clustering = clustering,
			numplt = as.integer(numplt),
			numclu = as.integer(numclu),
			maxitr = as.integer(maxitr),
			sils = double(maxitr),
			numitr = 0L,
			sumsim = double(numclu * numplt),
			clssiz = integer(numclu))

	out <- list(
		clustering = as.numeric(factor(r$clustering)),
		kept = sort(unique(r$clustering)), # partitions that did not become empty
		sils = (r$sils / numplt)[1:r$numitr],
		numitr = r$numitr)

	class(out) <- c("optsil", "clustering")
	attr(out, "call") <- match.call()
	attr(out, "timestamp") <- date()
	return(out)
}

#	optimise indicator values
.optindval <- function (comm, clustering, maxitr = 100, minsiz = 5) {
	numplt <- nrow(comm)
	numspc <- ncol(comm)
	clustering <- as.integer(.clustify(clustering))
	numcls <- max(clustering)

	#	species of plots, one plot after the other
	comm <- t(as.matrix(comm))
	i <- which(comm > 0)

	r <- .Fortran(F_optindval,
			ptr = as.integer(c(0, cumsum(colSums(comm > 0, na.rm = TRUE))) + 1),
			spc = as.integer((i - 1) %% numspc + 1),
			val = as.double(comm[i]),
			numocc = length(i),
			numplt = as.integer(numplt),
			numspc = as.integer(numspc),
			clustering = clustering,
			numcls = as.integer(numcls),
			maxitr = as.integer(maxitr),
			minsiz = as.integer(minsiz),
			sums = double(maxitr + 1),
			numitr = 0L,
			abu = double(numspc * numcls),
			occ = integer(numspc * numcls),
			clssiz = integer(numcls),
			totabu = double(numspc),
			top = integer(3 * numspc),
			sumind = double(numcls * numplt),
			crtpr = double(numspc))

	return(list(clustering = r$clustering, sums = r$sums[1:r$numitr],
		numitr = r$numitr))
}

#	partition analysis
.partana <- function (c, dist) {
	if (!inherits(dist, "dist")) {
		stop("dist must be an object of class dist")
	}
	distname <- deparse(substitute(dist))
	clustering <- as.integer(.clustify(c))
	numclu <- max(clustering)
	x <- (max(1, max(dist)) - as.matrix(dist)) / max(1, max(dist))
	numplt <- nrow(x)
	card <- tabulate(clustering, numclu)

	#	similarity of plots to clusters
	simptc <- matrix(0, nrow = numplt, ncol = numclu)
	for (i in seq_len(numplt)) {
		for (j in seq_len(numclu)) {
			s <- sum(x[i, clustering == j])
			if (clustering[i] == j) {
				simptc[i, j] <- if (card[j] > 1) (s - 1) / (card[j] - 1) else 1
			}
			else {
				simptc[i, j] <- s / card[j]
			}
		}
	}

	#	similarity of clusters to clusters
	simctc <- matrix(0, nrow = numclu, ncol = numclu)
	num <- sumnum <- den <- sumden <- 0
	for (i in seq_len(numclu)) {
		for (j in seq_len(numclu)) {
			s <- sum(x[clustering == i, clustering == j])
			if (i == j) {
				if (card[i] > 1) {
					n <- card[i]^2 - card[i]
					simctc[i, j] <- (s - card[i]) / n
					sumnum <- sumnum + simctc[i, i] * (n / 2)
					num <- num + n / 2
				}
			}
			else {
				simctc[i, j] <- s / (card[i] * card[j])
				sumden <- sumden + s
				den <- den + card[i] * card[j]
			}
		}
	}

	out <- list(ptc = simptc, ctc = simctc,
		ratio = (sumnum / num) / (sumden / den),
		clustering = clustering, distname = distname,
		names = attr(dist, "Labels"))

	attr(out, "call") <- match.call()
	class(out) <- "partana"
	attr(out, "timestamp") <- date()
	return(out)
}

#	table deviance
.tabdev <- function (x, clustering, nitr = 999, ...) {
	if (!is.data.frame(x)) x <- data.frame(x)
	clustering <- as.integer(.clustify(clustering))
	numplt <- nrow(x)
	numspc <- ncol(x)
	ntypes <- max(clustering)

	r <- .Fortran(F_tabdev,
			tab = as.double(as.matrix(x)),
			nrow = as.integer(numplt),
			ncol = as.integer(numspc),
			mu = clustering,
			ntypes = as.integer(ntypes),
			spcdev = double(numspc),
			totdev = 0,
			pval = double(numspc),
			nitr = as.integer(nitr),
			relsum = double(ntypes),
			colsum = double(ntypes),
			spcsum = double(numspc),
			pclass = integer(numplt),
			tclass = integer(numplt))

	spcdev <- data.frame(names(x), apply(x > 0, 2, sum), r$spcdev, round(r$pval, 3))
	names(spcdev) <- c("species", "numocc", "deviance", "pval")
	out <- list(spcdev = spcdev, totdev = r$totdev)

	class(out) <- "tabdev"
	attr(out, "call") <- match.call()
	attr(out, "timestamp") <- date()
	return(out)
}

#	dissimilarity diameters
.disdiam <- function (x, dist, digits = 3) {
	if (!inherits(dist, "dist")) {
		stop("dist must be an object of class dist")
	}
	clustering <- .clustify(x)
	cname <- levels(clustering)
	numclu <- length(cname)
	csize <- tabulate(clustering, numclu)
	nclustering <- as.numeric(clustering)
	dist <- as.matrix(dist)

	diam <- rep(0, numclu)
	for (i in seq_len(numclu)) {
		pnt <- nclustering == i
		diam[i] <- max(dist[pnt, pnt])
	}
	diam <- as.numeric(format(diam, digits = digits, nsmall = digits))

	res <- data.frame(cname, csize, diam)
	names(res) <- c("cluster", "N", "diameter")
	i <- res$N > 1
	mean <- sum(res$N[i] * res$diameter[i]) / sum(res$N[i])

	out <- list(diameters = res, mean = mean)
	class(out) <- "disdiam"
	return(out)
}

#	Murdoch preference function
.murdoch <- function (comm, type, minval = 0, minplt = 10) {
	type <- as.logical(.clustify(type))
	n <- apply(comm > minval, 2, sum)
	subcomm <- comm[, n >= minplt, drop = FALSE]
	n <- n[n >= minplt]
	pres <- apply(subcomm[type, , drop = FALSE] > 0, 2, sum)
	abs <- apply(subcomm[!type, , drop = FALSE] > 0, 2, sum)
	intype <- sum(type)
	outtype <- nrow(comm) - intype

	val <- log((pres / abs) * (outtype / intype))
	prob <- rep(1, ncol(subcomm))
	prob[val >= 0] <- 1 - phyper(pres - 1, intype, outtype, n)[val >= 0]
	prob[val < 0] <- 1 - phyper(abs - 1, outtype, intype, n)[val < 0]

	out <- list(minplt = minplt, nplots = n, type = type,
		pres = pres, abs = abs, murdoch = val, pval = prob)
	class(out) <- "murdoch"
	attr(out, "call") <- match.call()
	attr(out, "timestamp") <- date()
	return(out)
}

#	typal samples in a partition
.typal <- function (clustering, dist, k = 1) {
	if (!inherits(dist, "dist")) {
		stop("dist must be an object of class dist")
	}
	clustering <- as.integer(.clustify(clustering))
	classes <- seq_along(table(clustering))
	labels <- attr(dist, "Labels")
	ptc <- .partana(clustering, dist)$ptc
	sil <- cluster::silhouette(clustering, dist)

	#	names of the k samples with the highest values for each class
	top <- function (vals) {
		r <- matrix(NA, nrow = max(classes), ncol = k)
		for (i in classes) {
			j <- clustering == i
			r[i, ] <- labels[j][rev(order(vals(i)[j]))][1:k]
		}
		r <- data.frame(r)
		names(r) <- as.character(1:k)
		return(r)
	}

	return(list(
		partana = top(function (i) ptc[, i]),
		silhouette = top(function (i) sil[, 3])))
}

#	S3 methods for the objects returned by partana, tabdev, disdiam and murdoch
silhouette.partana <- function (x, dist, ...) {
	if (!inherits(dist, "dist")) {
		stop("dist must be an object of class dist")
	}
	out <- cluster::silhouette(as.numeric(.clustify(x)), dist, ...)
	row.names(out) <- attr(dist, "Labels")
	class(out) <- "silhouette"
	attr(out, "call") <- match.call()
	attr(out, "timestamp") <- date()
	return(out)
}

plot.partana <- function (x, panel = "all", zlim = range(x$ptc), col = heat.colors(12), ...) {
	numclu <- ncol(x$ptc)
	numplt <- nrow(x$ptc)
	set <- matrix(nrow = 0, ncol = numclu)
	for (i in seq_len(numclu)) {
		tmp <- x$ptc[x$clustering == i, , drop = FALSE]
		set <- rbind(set, tmp[rev(order(tmp[, i])), , drop = FALSE])
	}
	if (panel == "all" || panel == 1) {
		image(seq_len(numplt), seq_len(numclu), set, zlim = zlim, col = col,
			main = "Plot-to-Set Similarity", xlab = "Plots", ylab = "Set")
		if (panel == "all") readline("Hit return to continue\n")
	}
	if (panel == "all" || panel == 2) {
		image(seq_len(numclu), seq_len(numclu), x$ctc, zlim = zlim, col = col,
			main = "Set-to-Set Similarity", xlab = "Set", ylab = "Set")
		if (panel == "all" && length(x$ratio) > 1) {
			readline("Hit return to continue\n")
		}
	}
	if ((panel == "all" || panel == 3) && length(x$ratio) > 1) {
		plot(x$ratio, type = "b")
	}
}

summary.partana <- function (object, ...) {
	cat(paste("Number of clusters = ", nrow(object$ctc), "\n"))
	print(table(object$clustering))
	cat("\n")
	if (nrow(object$ctc) < 11) {
		print(object$ctc)
	}
	else {
		cat("Mean Within-cluster similarities\n\n")
		for (i in seq_len(nrow(object$ctc))) {
			cat(paste(i, format(object$ctc[i, i], digits = 4), "\n"))
		}
	}
	cat("\nRatio of Within-cluster similarity/Among-cluster similarity = ")
	if (length(object$ratio) > 1) {
		cat("", format(object$ratio[object$numitr], digits = 4), "in",
			object$numitr, "iterations\n")
	}
	else {
		cat("", format(object$ratio, digits = 4), "\n")
	}
}

summary.tabdev <- function (object, p = 0.05, ...) {
	r <- object$spcdev
	r <- r[r$pval <= p, ]
	return(r[order(r$pval), ])
}

print.disdiam <- function (x, ...) {
	print(x$diameters)
	cat(paste("\nMean = ", format(x$mean, digits = 4), "\n"))
}

print.murdoch <- function (x, digits = 5, ...) {
	r <- data.frame(x$murdoch, round(x$pval, digits))
	names(r) <- c("murdoch_value", "pval")
	return(r)
}

summary.murdoch <- function (object, pval = 0.05, digits = 3, ...) {
	r <- data.frame(round(object$murdoch, digits), round(object$pval, digits))
	r <- r[object$pval <= pval, ]
	names(r) <- c("murdoch", "pval")
	print(r[rev(order(r$murdoch)), ])
}

plot.murdoch <- function (x, axtype = 1, pval = 0.05, ...) {
	xval <- if (axtype == 1) x$nplots else x$pres
	y <- x$murdoch

	#	draw infinite values beyond the finite ones
	high <- any(y == Inf)
	low <- any(y == -Inf)
	if (high) y[y == Inf] <- floor(max(y[y != Inf])) + 2
	if (low) y[y == -Inf] <- ceiling(min(y[y != -Inf])) - 2

	at <- pretty(range(y))
	labels <- as.character(at)
	n <- length(at)
	y[y == min(y)] <- min(at)
	y[y == max(y)] <- max(at)
	if (low) labels[1] <- "-Inf"
	if (high) labels[n] <- "Inf"

	plot(xval, y, ylim = range(at), xlab = "Number of Plots",
		ylab = "Murdoch Index", axes = FALSE, frame.plot = TRUE, type = "n")
	axis(1, at = pretty(range(xval)))
	axis(2, at = at, labels = labels)

	#	zigzag to mark a break of the y-axis
	axis.break <- function (at) {
		usr <- par("usr")
		dx <- 0.01 * (usr[2] - usr[1])
		dy <- 0.01 * (usr[4] - usr[3])
		y <- at + dy * c(-1.5, -0.5, 0.5, 1.5)
		lines(rep(usr[1], 2), range(y), col = "white", lwd = 3, xpd = TRUE)
		lines(usr[1] + dx * c(0, -1, 1, 0), y, xpd = TRUE)
	}
	if (low) axis.break(mean(at[1:2]))
	if (high) axis.break(mean(at[c(n - 1, n)]))

	s <- x$pval <= pval
	points(xval[y > 0 & s], y[y > 0 & s], pch = "+")
	points(xval[y < 0 & s], y[y < 0 & s], pch = "-")
	points(xval[!s], y[!s], pch = 1)

	if (interactive()) {
		test <- readline("Do you want to identify particular species (Y or N) : ")
		if (toupper(test) == "Y") identify(xval, y, names(x$pres))
	}
}
