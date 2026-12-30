#	colours for partitions and methods, also used to plot class VegsoupOptimstride
.partitionColors <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac",
	"#008a17", "#6a4ce2", "#ec4647", "#191919")

#	partitions in ordination space

#	principal coordinates of the dissimilarities that are used for classification
.partitionOrdination <- function (x) {
	d <- as.dist(x)
	if (anyNA(d)) stop("dissimilarities contain missing values", call. = FALSE)
	capscale(d ~ 1)
}

#	site scores and labels of axes, for objects of function capscale() with explained variation
.partitionScores <- function (ord, choices, plots) {
	constrained <- inherits(ord, "cca")
	get <- function (choices) {
		#	distances among plots are preserved if sites are scaled
		r <- if (constrained) {
			scores(ord, display = "sites", choices = choices, scaling = "sites")
		} else {
			scores(ord, display = "sites", choices = choices)
		}
		r <- as.matrix(r)
		if (ncol(r) < length(choices) || anyNA(r)) stop("not enough axes")
		return(r)
	}
	if (is.null(choices)) {
		#	there may be less than three axes
		r <- tryCatch(get(1:3), error = function (e) tryCatch(get(1:2), error = function (e) NULL))
	} else {
		if (!is.numeric(choices) || length(choices) < 2 || anyDuplicated(choices)) {
			stop("choices must give at least two different axes", call. = FALSE)
		}
		r <- tryCatch(get(choices), error = function (e) NULL)
	}
	if (is.null(r)) stop("ordination does not have the axes needed", call. = FALSE)

	if (is.null(rownames(r)) || !all(plots %in% rownames(r))) {
		stop("ordination must contain all plots of x", call. = FALSE)
	}
	r <- r[plots, , drop = FALSE]

	labels <- colnames(r)
	if (is.null(labels)) labels <- paste("Axis", if (is.null(choices)) seq_len(ncol(r)) else choices)
	if (constrained) {
		e <- eigenvals(ord)
		e <- e / sum(e)
		labels <- paste0(labels, " (", format(round(100 * e[labels], 1), trim = TRUE), " %)")
	}
	return(list(scores = r, labels = labels))
}

#	ellipse that is expected to contain a share of conf of the points,
#	NULL if there are not enough points
.partitionEllipse <- function (xy, conf) {
	if (nrow(xy) < 3) return(NULL)
	e <- eigen(cov(xy), symmetric = TRUE)
	a <- seq(0, 2 * pi, length.out = 101)
	r <- sqrt(qchisq(conf, 2) * pmax(e$values, 0))
	r <- cbind(r[1] * cos(a), r[2] * sin(a)) %*% t(e$vectors)
	return(sweep(r, 2, colMeans(xy), "+"))
}

#	plot method
setMethod("plot",
	signature(x = "VegsoupPartition", y = "missing"),
	function (x, ord, choices = NULL, spider = TRUE, ellipse = TRUE, conf = 0.68, label = TRUE, legend, col, pch, cex = 1, main = NULL, ...) {
	if (length(conf) != 1 || !is.numeric(conf) || is.na(conf) || conf <= 0 || conf >= 1) {
		stop("conf must be between 0 and 1", call. = FALSE)
	}
	p <- partitioning(x)
	n <- table(p)
	id <- names(n)
	nms <- partitionNames(x)
	g <- match(as.character(p), id)
	k <- length(id)

	if (missing(ord)) ord <- .partitionOrdination(x)
	s <- .partitionScores(ord, choices, rownames(x))
	xy <- s$scores
	if (missing(legend)) legend <- ncol(xy) > 2

	#	colours and symbols have different periods, combinations repeat after 45 partitions
	if (missing(col)) col <- .partitionColors
	if (missing(pch)) pch <- 21:25
	col <- rep(col, length.out = k)
	pch <- rep(pch, length.out = k)
	filled <- pch %in% 21:25

	pairs <- combn(ncol(xy), 2)
	centre <- rowsum(xy, g) / as.vector(n)
	ell <- lapply(seq_len(ncol(pairs)), function (j) {
		lapply(seq_len(k), function (i) {
			if (ellipse) .partitionEllipse(xy[g == i, pairs[, j], drop = FALSE], conf)
		})
	})
	#	the same scale for all axes, nothing is cut off
	lim <- range(xy, unlist(ell))

	panel <- function (j, xlab, ylab, xaxt, yaxt) {
		a <- pairs[, j]
		.plotArgs(list(x = lim, y = lim, type = "n", xlab = xlab, ylab = ylab,
			xaxt = xaxt, yaxt = yaxt, xlim = lim, ylim = lim, asp = 1, las = 1), ...)
		abline(h = 0, v = 0, col = "grey85")
		for (i in seq_len(k)) {
			e <- ell[[j]][[i]]
			if (!is.null(e)) {
				polygon(e, col = adjustcolor(col[i], 0.12),
					border = adjustcolor(col[i], 0.8))
			}
		}
		if (spider) {
			segments(centre[g, a[1]], centre[g, a[2]], xy[, a[1]], xy[, a[2]],
				col = adjustcolor(col[g], 0.35))
		}
		points(xy[, a[1]], xy[, a[2]], pch = pch[g], cex = cex,
			col = ifelse(filled, "white", col)[g], bg = col[g], lwd = 0.5)
		if (label) {
			#	numbers if names are given by the legend
			l <- if (legend) id else nms
			w <- strwidth(l, font = 2) / 2 + strwidth("n") / 3
			h <- strheight(l, font = 2) / 2 + strheight("n") / 2.5
			for (i in order(n)) {
				u <- centre[i, a[1]]
				v <- centre[i, a[2]]
				rect(u - w[i], v - h[i], u + w[i], v + h[i], col = "white", border = col[i], lwd = 1.5)
				text(u, v, l[i], font = 2)
			}
		}
	}
	key <- function (where, ...) {
		graphics::legend(where, pch = pch, col = ifelse(filled, "white", col), pt.bg = col,
			pt.lwd = 0.5, title = "Partition (plots)", bty = "n",
			legend = paste0(ifelse(nms == id, id, paste(id, nms)), " (", n, ")"), ...)
	}

	if (ncol(xy) == 2) {
		#	a single panel, can be combined with other plots
		panel(1, s$labels[1], s$labels[2], "s", "s")
		if (!is.null(main)) title(main)
		if (legend) key("topright", cex = 0.8)
	} else {
		#	lower triangle of a matrix of plots, axes are shared, legend in the upper triangle
		m <- ncol(xy) - 1
		op <- par(mfrow = c(m, m), mar = c(0.5, 0.5, 0.5, 0.5), mgp = c(2.4, 0.7, 0),
			oma = c(4, 4, if (is.null(main)) 0.5 else 3, 0.5))
		on.exit(par(op))
		for (r in seq_len(m) + 1) {
			for (j in seq_len(m)) {
				if (j < r) {
					panel(which(pairs[1, ] == j & pairs[2, ] == r), "", "",
						if (r == m + 1) "s" else "n", if (j == 1) "s" else "n")
					if (r == m + 1) mtext(s$labels[j], 1, line = 2.4, cex = par("cex"))
					if (j == 1) mtext(s$labels[r], 2, line = 2.7, cex = par("cex"))
				} else {
					plot.new()
					if (legend && r == 2 && j == m) {
						nc <- 1
						size <- function () key("center", ncol = nc, plot = FALSE)$rect
						#	more columns, then smaller, until all partitions fit
						if (size()$h > 1) nc <- 2
						z <- min(1, 1 / size()$h, 1 / size()$w)
						key("center", ncol = nc, cex = z)
					}
				}
			}
		}
		if (!is.null(main)) mtext(main, 3, line = 1, outer = TRUE, font = 2)
	}
	return(invisible(ord))
	}
)


#	to do!

.VegsoupPartitionConstancyHeatmap <- function (x, ...) {
#	x <- prt
if (!inherits(x, "VegsoupPartition"))
	stop("supply an object of class VegsoupPartition")
#	x = prt
k1 <- as.logical(x)
x <- x@spread	
k <- sort(unique(sapply(x, max)))

if (max(k) > 1) {
x <- sapply(x, table)

tmp <- vector("list", length = length(x))

for (i in seq(along = x)) {
	#	i = 1
	xi <- as.matrix(x[[i]])
	m <- matrix(0, max(k), 1)
	m[as.numeric(rownames(xi)),] <- xi
	colnames(m) <- names(x)[i]
	tmp[[i]] <- m
}

res <- matrix(0, max(k), length(tmp),
	dimnames = list(c(1:max(k)), sapply(tmp, colnames)))

for(i in seq_len(ncol(res))) {
res[,i] <- tmp[[i]]	
}

cols <- cm.colors(max(res))
cols[1] <- NA

#rownames(res) <- gsub(".kl", "", rownames(res), fixed = TRUE)
} else {
res <- k1
cols <- cm.colors(max(res))
cols[1] <- NA
}
res <- t(res > 0)
mode(res) <- "numeric"

cols <- c("grey80", "grey20")
ind <- heatmap(res,# col = cols,
 	hclustfun = function (x) hclust(x, method = "ward"),
	distfun = function (x) vegan::vegdist(wisconsin(x), "bray"),
	cexRow = 0.5,
	scale = "none")
	
res <- res[ind$rowInd, ind$colInd]
res <- as.data.frame(t(res))
return(invisible(res))
}

.VegsoupPartitionSpreadHeatmap <- function (x, ...)
{
#	x <- prt
if (!inherits(x, "VegsoupPartition"))
	stop("supply an object of class VegsoupPartition")

k1 <- as.logical(x)
x <- spread(x)	
k <- sort(unique(sapply(x, max)))

if (max(k) > 1) {
x <- sapply(x, table)

tmp <- vector("list", length = length(x))

for (i in seq(along = x)) {
	#	i = 1
	xi <- as.matrix(x[[i]])
	m <- matrix(0, max(k), 1)
	m[as.numeric(rownames(xi)),] <- xi
	colnames(m) <- names(x)[i]
	tmp[[i]] <- m
}

res <- matrix(0, max(k), length(tmp),
	dimnames = list(c(1:max(k)), sapply(tmp, colnames)))

for(i in seq_len(ncol(res))) {
res[,i] <- tmp[[i]]	
}

cols <- cm.colors(max(res))
cols[1] <- NA

#rownames(res) <- gsub(".kl", "", rownames(res), fixed = TRUE)
} else {
res <- k1
cols <- cm.colors(max(res))
cols[1] <- NA
}
res <- t(res > 0)
mode(res) <- "numeric"

cols <- c("grey90", "grey10")
ind <- heatmap(res, col = cols,
 	hclustfun = function (x) hclust(x, method = "ward"),
	distfun = function (x) vegdist(wisconsin(x), "bray"),
	cexRow = 0.5,
	scale = "none")
	
res <- res[ind$rowInd, ind$colInd]
res <- as.data.frame(t(res))
return(invisible(res))
}
