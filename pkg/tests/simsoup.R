#	simulated data with a known number of groups

require(vegsoup)

x <- simsoup(50, 120, k = 4, seed = 1)
stopifnot(inherits(x, "VegsoupPartition"), validObject(x))
stopifnot(nrow(x) == 50, ncol(x) <= 120, getK(x) == 4)
stopifnot(as.vector(table(partitioning(x))) == c(13, 13, 12, 12))
#	partition and sites data are those of the same plots
stopifnot(partitioning(x) == x$group, !is.unsorted(rownames(x)))
stopifnot(identical(names(partitioning(x)), rownames(x)))
stopifnot(rowSums(as.logical(x)) > 0, colSums(as.logical(x)) > 0)
v <- as.numeric(species(x)$cov)
stopifnot(v >= 0.1, v <= 100)

#	reproducible
stopifnot(identical(species(x)$cov, species(simsoup(50, 120, k = 4, seed = 1))$cov))
stopifnot(!identical(species(x)$cov, species(simsoup(50, 120, k = 4, seed = 2))$cov))

#	size of groups, a group may be a single plot
x <- simsoup(size = c(20, 9, 1), seed = 1)
stopifnot(nrow(x) == 30, as.vector(table(partitioning(x))) == c(20, 9, 1))

#	clear groups are found by common methods, with and without cover
x <- simsoup(60, 250, k = 3, separation = 0.5, seed = 1)
for (d in c("pa", "none")) {
	if (d == "pa") decostand(x) <- "pa" else decostand(x) <- NULL
	for (m in c("ward", "flexible")) {
		s <- table(partitioning(x), partitioning(VegsoupPartition(x, k = 3, method = m)))
		stopifnot(rowSums(s > 0) == 1, colSums(s > 0) == 1)
	}
}
#	true groups remain if dissimilarities change
vegdist(x) <- "jaccard"
stopifnot(partitioning(x) == x$group)
r <- predstride(x, k = 5, nitr = 19, seed = 1, verbose = FALSE)$gain
stopifnot(r$gain[1:2] > r$upper[1:2])

#	no groups
x <- simsoup(40, 100, k = 1, seed = 1)
stopifnot(getK(x) == 1, partitioning(x) == 1, names(x) == "group")

#	variation in species numbers
f <- function (x) sd(rowSums(as.logical(x)))
stopifnot(f(simsoup(k = 1, richness = 1, seed = 1)) > 2 * f(simsoup(k = 1, seed = 1)))

#	gradient, position is related to species composition
x <- simsoup(60, 200, k = 1, gradient = 1, seed = 1)
stopifnot(is.numeric(x$gradient))
p <- cmdscale(vegdist(as.logical(x) * 1, "bray"), k = 1)
stopifnot(abs(cor(p[, 1], x$gradient)) > 0.8)

#	tiny data sets, plots without species get one
for (s in 1:20) {
	x <- simsoup(3, 2, k = 1, seed = s)
	stopifnot(nrow(x) == 3)
}

#	errors
e <- function (...) inherits(try(simsoup(...), silent = TRUE), "try-error")
stopifnot(e(i = 3, k = 4), e(k = 0), e(k = 2, separation = 0), e(separation = 2),
	e(size = c(5, 0)), e(size = c(5, 5), k = 3), e(size = c(5, 5), i = 11),
	e(j = 1), e(richness = -1), e(gradient = NA))
