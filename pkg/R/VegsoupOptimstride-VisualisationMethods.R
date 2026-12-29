#	arguments given by the user replace defaults
.plotArgs <- function (args, ...) {
	dots <- list(...)
	args[names(dots)] <- dots
	do.call("plot", args)
}

#	several panels, one for each method
.panels <- function (n) {
	if (n > 1) par(mfrow = grDevices::n2mfrow(n)) else NULL
}

#	OptimClass1 or OptimClass2, a curve for each method
.plotStrideCurves <- function (oc, max.points, col, lty, args, ...) {
	k <- seq_len(ncol(oc))
	.plotArgs(c(list(x = k, y = rep(0, length(k)), type = "n", ylim = c(0, max(oc, 1))), args), ...)
	for (i in seq_len(nrow(oc))) {
		lines(k, oc[i, ], lty = lty[i], col = col[i], lwd = 2)
		if (max.points && max(oc[i, ]) > 0) {
			points(which.max(oc[i, ]), max(oc[i, ]), pch = 19, col = col[i])
		}
	}
	legend("bottomright", legend = rownames(oc), lty = lty, col = col, lwd = 2,
		inset = 0.04, box.lty = 0, bg = "#ffffffcc")
}

#	number of faithful species in each partition
#	r: list of numbers of faithful species for a single method
.plotStridePartitions <- function (r, oc.threshold, .main, ramp, .sub, ...) {
	k <- length(r)
	r <- lapply(r, sort, decreasing = TRUE)
	top <- max(unlist(r), 1)
	#	square roots, there are many low values
	shade <- function (x) ifelse(x == 0, "white", ramp[1 + round(sqrt(x / top) * (length(ramp) - 1))])

	.plotArgs(list(x = NA, xlim = c(1.5, k + 0.5), ylim = c(0.5, k + 0.5), main = .main, sub = .sub,
		xlab = "Number of partitions", ylab = "Partitions, ranked by faithful species"), ...)
	for (i in 2:k) {
		y <- seq_along(r[[i]])
		rect(i - 0.5, y - 0.5, i + 0.5, y + 0.5, col = shade(r[[i]]), border = "grey80")
	}
	#	numbers must fit into cells
	cex <- min(1, 0.9 * par("pin")[1] / k / max(strwidth(top, units = "inches"), 0.01),
		0.8 * par("pin")[2] / k / strheight(top, units = "inches"))
	if (cex >= 0.4) {
		for (i in 2:k) {
			text(i, seq_along(r[[i]]), r[[i]], cex = cex,
				col = ifelse(r[[i]] > top * 0.3, "white", "black"))
		}
	}
	#	OptimClass2
	n <- vapply(r, function (x) sum(x >= oc.threshold), 0)[-1]
	lines(rep(2:k, each = 2) + c(-0.5, 0.5), rep(n, each = 2) + 0.5, lwd = 2)

	v <- unique(round(top * c(0, 0.1, 0.4, 1)))
	legend("topleft", legend = v, fill = shade(v), border = "grey80", bty = "n",
		title = "Faithful species", cex = 0.8)
}

#	OptimClass1 for several thresholds of the Fisher test
#	oc: matrix, thresholds in rows
.plotStrideThresholds <- function (oc, .main, col, ...) {
	k <- seq_len(ncol(oc))
	lty <- rep(1:6, length.out = nrow(oc))
	.plotArgs(list(x = k, y = rep(0, length(k)), type = "n", ylim = c(0, 1), main = .main,
		xlab = "Number of partitions", ylab = "OptimClass1, relative to maximum"), ...)
	for (i in seq_len(nrow(oc))) {
		if (max(oc[i, ]) == 0) next
		lines(k, oc[i, ] / max(oc[i, ]), lty = lty[i], col = col[i], lwd = 2)
		points(which.max(oc[i, ]), 1, pch = 19, col = col[i])
	}
	legend("bottomright", legend = rownames(oc), lty = lty, col = col, lwd = 2,
		title = "Fisher test threshold", inset = 0.04, box.lty = 0, bg = "#ffffffcc", cex = 0.8)
}

#	plot method
setMethod("plot",
	signature(x = "VegsoupOptimstride", y = "missing"),
	function (x, mode = 1, oc.threshold = 2, method, retain = FALSE, ft.threshold, col, lty, ...) {

	METHODS <- vegsoup::method(x) # for dispatch to work
	if (!any(mode == 1:4)) stop("mode must be 1, 2, 3 or 4")
	if (missing(method)) {
		m <- seq_along(METHODS)
	} else {
		m <- match(match.arg(method, METHODS, several.ok = TRUE), METHODS)
	}
	nm <- length(m)

	#	a method always has the same colour and line type
	if (missing(col)) {
		col <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647", "#191919")
		col <- rep(col, length.out = length(METHODS))[m]
	}
	if (missing(lty)) lty <- rep(1:6, length.out = length(METHODS))[m]
	col <- rep(col, length.out = nm)
	lty <- rep(lty, length.out = nm)
	blues <- colorRampPalette(c("#cce3fd", "#84b9f3", "#257de0", "#0e3d7e"))

	if (mode == 4) {
		if (missing(ft.threshold)) ft.threshold <- 10^-(2:6)
		.checkFtThreshold(ft.threshold, single = FALSE)
		ft.threshold <- sort(unique(ft.threshold), decreasing = TRUE)
		r <- .strideIndicators(x, ft.threshold, x@optimstride$settings$args$alternative,
			.stridePartitionings(x)[m])
		oc <- lapply(seq_len(nm), function (i) {
			oc <- t(vapply(r, function (y) vapply(y[[i]], sum, 0), numeric(getK(x))))
			dimnames(oc) <- list(format(ft.threshold, scientific = TRUE, trim = TRUE), seq_len(getK(x)))
			oc
		})
		names(oc) <- METHODS[m]
		op <- .panels(nm)
		if (!is.null(op)) on.exit(par(op))
		for (i in seq_len(nm)) {
			.plotStrideThresholds(oc[[i]], METHODS[m][i],
				blues(length(ft.threshold) + 1)[-1], ...)
		}
		return(invisible(oc))
	}

	#	another threshold for this plot only
	if (!missing(ft.threshold)) threshold(x) <- ft.threshold
	sub <- paste("Fisher's exact test, threshold",
		format(vegsoup::threshold(x), scientific = TRUE))

	if (mode == 1) {
		oc <- optimclass1(x)[m, , drop = FALSE]
		.plotStrideCurves(oc, TRUE, col, lty,
			list(xlab = "OptimClass1", ylab = "No. of significant indicator species", sub = sub), ...)
		p <- unlist(peaks(x)[m])
		if (length(p) > 0) rug(p, side = 3, lwd = 5, col = "grey80", ticksize = -0.03, quiet = TRUE)
		#	add rug axes to help eye-balling curve peaks
		rug(1:getK(x), side = 3, quiet = TRUE)
		rug(1:getK(x), side = 1, quiet = TRUE)
		axis(3)
	}
	if (mode == 2) {
		oc <- optimclass2(x, threshold = oc.threshold)[m, , drop = FALSE]
		.plotStrideCurves(oc, FALSE, col, lty,
			list(xlab = "OptimClass2", ylab = paste("No. of partitions with at least",
				oc.threshold, "significant indicator species"), sub = sub,
				panel.first = quote(abline(0, 1, col = "grey80", lwd = 4))), ...)
		rug(1:getK(x), side = 3, quiet = TRUE)
	}
	if (mode == 3) {
		oc <- stride(x)[m]
		op <- .panels(nm)
		if (!is.null(op)) on.exit(par(op))
		for (i in seq_len(nm)) {
			.plotStridePartitions(oc[[i]], oc.threshold, METHODS[m][i], blues(50), sub, ...)
		}
	}
	return(invisible(oc))
	}
)
