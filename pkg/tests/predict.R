#	assign plots to existing partitions

require(vegsoup)

centroid <- vegsoup:::.predictCentroid
loglik <- vegsoup:::.predictSpecies
optpred0 <- vegsoup:::.optpred
fails <- function (x, text) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(text, r)
}
warns <- function (x, text) {
	r <- NULL
	withCallingHandlers(x, warning = function (w) {
		r <<- c(r, conditionMessage(w))
		invokeRestart("muffleWarning")
	})
	any(grepl(text, r))
}

data(windsfeld)

#	centroids: compared with coordinates for Euclidean distances
set.seed(1)
z <- matrix(rnorm(80), 20)
p <- c(rep(1:3, c(8, 5, 2)), 4L)
n <- length(p)
r <- centroid(as.matrix(dist(z)), p)
f <- function (i, use) sum((z[i, ] - colMeans(z[use, , drop = FALSE]))^2)
for (j in 1:4) {
	stopifnot(all.equal(r$new[, j],
		sapply((n + 1):20, f, use = which(p == j)), check.attributes = FALSE))
	s <- sapply(seq_len(n), function (i) f(i, setdiff(which(p == j), i)))
	s[is.nan(s)] <- NA # partition of a single plot
	stopifnot(all.equal(unname(r$own[, j]), s))
}

#	species: compared with a calculation plot by plot and with the criterion of optpred
x <- as.logical(windsfeld)[1:40, ]
x <- cbind(x[, colSums(x) > 0], all = 1L) # a species in all plots
y <- x[31:40, ]
x <- x[1:30, ]
i <- colSums(x) > 0
x <- x[, i]
y <- y[, i]
p <- rep(1:3, c(17, 12, 1))
o <- optpred0(x, p, maxitr = 0)
f <- function (v, use, all) {
	q <- (colSums(x[all, ]) + 0.5) / (length(all) + 1)
	q <- (colSums(x[use, , drop = FALSE]) + o$shrink * q) / (length(use) + o$shrink)
	-sum(log(ifelse(v == 1, q, 1 - q)))
}
r <- loglik(x, p, y)
for (j in 1:3) {
	stopifnot(all.equal(unname(r$new[, j]),
		unname(apply(y, 1, f, use = which(p == j), all = 1:30))))
	s <- sapply(1:30, function (i) f(x[i, ], setdiff(which(p == j), i), (1:30)[-i]))
	if (j == 3) s[30] <- NA
	stopifnot(all.equal(unname(r$own[, j]), s))
}
p <- rep(1:3, each = 10)
stopifnot(all.equal(-sum(loglik(x, p, y)$own[cbind(1:30, p)]), optpred0(x, p, maxitr = 0)$start))

#	plots left out give the same result as new plots
x <- VegsoupPartition(windsfeld, k = 4)
p <- partitioning(x)
r <- predict(x)
v <- predict(x, type = "values")
stopifnot(identical(rownames(r), rownames(x)), identical(dim(v), c(nrow(x), 4L)))
stopifnot(names(r) == c("partition", "second", "margin", "typical"))
stopifnot(r$partition == apply(v, 1, which.min), r$partition != r$second)
stopifnot(all.equal(r$margin, unname(apply(v, 1, function (x) diff(sort(x)[1:2])))))
stopifnot(r$typical > 0, r$typical <= 1, mean(r$partition == p) > 0.8)
for (i in c(1, 50, 101)) {
	y <- VegsoupPartition(windsfeld[-i, ], clustering = p[-i])
	stopifnot(all.equal(predict(y, windsfeld[i, ], type = "values"), v[i, , drop = FALSE]))
	s <- predict(y, windsfeld[i, ])
	stopifnot(s$partition == r$partition[i], s$second == r$second[i])
	#	the plot itself counts in both cases
	if (r$partition[i] == p[i]) stopifnot(all.equal(s$typical, sum(
		predict(x, type = "values")[p == p[i], p[i]] >= v[i, p[i]] - 1e-9) / sum(p == p[i])))
}
o <- optpred(x)
stopifnot(mean(predict(o, method = "species")$partition == partitioning(o)) > 0.9)
v <- predict(x, method = "species", type = "values")
stopifnot(v < 0, predict(x, method = "species")$partition == apply(v, 1, which.max))

#	the order of plots in newdata and plots among them don't matter
i <- c(3, 40, 77, 90)
y <- VegsoupPartition(windsfeld[-i, ], clustering = p[-i])
for (m in c("centroid", "species")) {
	r <- predict(y, windsfeld[i, ], method = m)
	s <- predict(y, windsfeld[rev(i), ], method = m)
	stopifnot(identical(rownames(r), rownames(windsfeld)[i]))
	stopifnot(all.equal(r, s[rownames(r), ]))
	stopifnot(all.equal(r[2, ], predict(y, windsfeld[i[2], ], method = m)))
	u <- as.logical(windsfeld[i, ])
	stopifnot(r$unknown == rowSums(u[, !colnames(u) %in% colnames(y)]))
}
#	generic of package stats, and classes that extend VegsoupPartition
stopifnot(identical(stats::predict(y, windsfeld[i, ]), predict(y, windsfeld[i, ])))
stopifnot(identical(predict(fidelity(y), windsfeld[i, ]), predict(y, windsfeld[i, ])))

#	settings of the partitioning apply
z <- y
decostand(z) <- "hellinger"
vegdist(z) <- "euclidean"
z <- VegsoupPartition(z, clustering = p[-i])
w <- windsfeld
decostand(w) <- "hellinger"
vegdist(w) <- "euclidean"
w <- VegsoupPartition(w, clustering = p)
for (j in i) {
	z <- VegsoupPartition(as(w, "Vegsoup")[-j, ], clustering = p[-j])
	stopifnot(all.equal(predict(z, windsfeld[j, ], type = "values"),
		predict(w, type = "values")[j, , drop = FALSE]))
}
decostand(z) <- "wisconsin"
stopifnot(warns(predict(z, windsfeld[i, ]), "depend on the whole data set"))
decostand(z) <- "cap"
layers(z) <- c("ml", "hl", "sl", "tl2", "tl1")
y1 <- windsfeld[i, ]
layers(y1) <- layers(z)[layers(z) %in% layers(y1)]
stopifnot(!warns(predict(z, y1), "."))

#	objects with new plots, numbers of partitions don't change
b <- predict(y, windsfeld[i, ], type = "partition")
stopifnot(validObject(b), nrow(b) == nrow(windsfeld), getK(b) == 4, vegdist(b) == vegdist(y))
stopifnot(partitioning(b)[rownames(y)] == partitioning(y))
stopifnot(partitioning(b)[rownames(windsfeld)[i]] == predict(y, windsfeld[i, ])$partition)
stopifnot(all.equal(as.numeric(b)[rownames(windsfeld), colnames(windsfeld)], as.numeric(windsfeld)))

#	a plot without known species is not assigned
u <- windsfeld[i, ]
n <- species(u)$plot == rownames(u)[1]
u@species@data$abbr[n] <- paste0("unknown", seq_len(sum(n)))
t <- taxonomy(taxonomy(windsfeld))
a <- setdiff(species(u)$abbr, t$abbr)
t <- rbind(t, transform(t[seq_along(a), ], abbr = a, taxon = a))
u@taxonomy <- taxonomy(t[t$abbr %in% species(u)$abbr, ])
r <- predict(y, u)
j <- seq_along(i) == 1
stopifnot(is.na(r$partition[j]), is.na(r$typical[j]), r$unknown[j] == sum(n), !is.na(r[!j, ]))
stopifnot(warns(b <- predict(y, u, type = "partition"), "omit plots"), nrow(b) == nrow(y) + 3)
stopifnot(fails(predict(y, u[j, ]), "no common species"))

#	names of taxa are compared
t <- taxonomy(windsfeld)
t@data$taxon[1] <- "something else"
u <- windsfeld
u@taxonomy <- t
stopifnot(warns(predict(x, u), "something else"))

#	layers
u <- layers(windsfeld, collapse = "0l")
stopifnot(fails(predict(x, u), "layers have to be the same"))

#	partitions of a single plot, and a single partition
q <- p
q[1] <- 5
y <- VegsoupPartition(windsfeld, clustering = q)
for (m in c("centroid", "species")) {
	r <- predict(y, method = m)
	stopifnot(!is.na(r$partition), r$partition[1] != 5)
	stopifnot(is.na(predict(y, method = m, type = "values")[1, 5]))
	r <- predict(VegsoupPartition(windsfeld, k = 1), method = m)
	stopifnot(r$partition == 1, is.na(r$second), is.na(r$margin), !is.na(r$typical))
}
stopifnot(fails(predict(x, type = "partition"), "needs newdata"))
stopifnot(fails(predict(x, as.matrix(windsfeld)), "must be of class Vegsoup"))
