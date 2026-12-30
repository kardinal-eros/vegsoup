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

#	location of plots, species do not change without regional flora
km <- function (x) vegsoup:::.predregionCoordinates(x)
#	share of plots with the nearest neighbour in the same group
near <- function (x) {
	d <- as.matrix(dist(km(x)))
	diag(d) <- Inf
	mean(partitioning(x)[apply(d, 1, which.min)] == partitioning(x))
}
x <- simsoup(200, 100, k = 4, seed = 1)
y <- simsoup(200, 100, k = 4, extent = 50, seed = 1)
z <- simsoup(200, 100, k = 4, extent = 50, patchiness = 1, seed = 1)
stopifnot(validObject(y), validObject(z), names(z) == "group")
stopifnot(identical(species(x), species(y)), identical(species(x), species(z)))
stopifnot(identical(partitioning(x), partitioning(z)), z$group == partitioning(z))
stopifnot(identical(coordinates(z), coordinates(simsoup(200, 100, k = 4, extent = 50, patchiness = 1, seed = 1))))
stopifnot(!anyDuplicated(coordinates(z)))
#	size of the square, coordinates are centred on the mean of plots
r <- apply(km(y), 2, function (x) diff(range(x)))
stopifnot(r > 45, r < 51)
#	groups have own areas, smaller ones with a small range
stopifnot(near(y) < 0.4, near(z) > 0.75)
r <- near(simsoup(200, 100, k = 4, extent = 50, patchiness = 1, range = 3, seed = 1))
stopifnot(r > near(y), r < near(z))

#	random surfaces: variance and correlation
f <- vegsoup:::.simsoupSurface
set.seed(1)
s <- f(cbind(c(0, 5, 10, 20), 0), 20000, range = 10)
stopifnot(abs(cor(t(s))[1, ] - exp(-c(0, 0.5, 1, 2)^2)) < 0.03, abs(apply(s, 1, var) - 1) < 0.05)

#	areas match the size of groups
for (n in list(5, c(80, 15, 5), c(1, 99), rep(10, 10))) {
	a <- vegsoup:::.simsoupAreas(f(matrix(runif(4000, 0, 50), ncol = 2), length(n), 10), n)
	stopifnot(abs(tabulate(a, length(n)) - 2000 * n / sum(n)) <= pmax(1, 100 * n / sum(n)))
}
#	groups of a single plot, few localities
x <- simsoup(size = c(30, 1, 1), j = 50, extent = 20, patchiness = 1, localities = 2, seed = 1)
stopifnot(as.vector(table(partitioning(x))) == c(30, 1, 1))

#	plots clustered in localities
x <- simsoup(100, 50, k = 2, extent = 50, localities = 5, seed = 1)
stopifnot(length(unique(cutree(hclust(dist(km(x)), "single"), h = 2))) <= 5)
stopifnot(max(dist(km(x))) > 10)

#	regional flora: distant plots of the same group are less similar
r <- sapply(c(0, 1.5), function (f) {
	x <- simsoup(100, 200, k = 1, extent = 50, flora = f, seed = 1)
	cor(as.vector(dist(km(x))), as.vector(vegdist(as.logical(x) * 1, "bray")))
})
stopifnot(abs(r[1]) < 0.1, r[2] > 0.2)

#	errors
e <- function (...) inherits(try(simsoup(...), silent = TRUE), "try-error")
stopifnot(e(i = 3, k = 4), e(k = 0), e(k = 2, separation = 0), e(separation = 2),
	e(size = c(5, 0)), e(size = c(5, 5), k = 3), e(size = c(5, 5), i = 11),
	e(j = 1), e(richness = -1), e(gradient = NA),
	e(patchiness = 1), e(localities = 3), e(flora = 1), e(extent = -1),
	e(extent = 10, patchiness = 2), e(extent = 10, range = 0),
	e(extent = 10, localities = -1), e(extent = 10, flora = -1))
