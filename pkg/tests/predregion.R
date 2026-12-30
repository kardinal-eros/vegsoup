#	prediction strength across regions

require(vegsoup)

#	each plot is a region of its own, same as random halves apart from the order of plots
x <- simsoup(60, 200, k = 3, separation = 0.9, seed = 2)
r <- predregion(x, k = 6, region = 1:60, nitr = 5, method = "ward", seed = 1)
stopifnot(r$k == 3, r$strength$strength[3] > 0.95, r$strength$rand[3] > 0.95)
stopifnot(r$regions == 60, is.na(r$size))

#	definition for a single split, independent of the code of predstrength()
f <- function (Xd, X, k) cutree(hclust(Xd, "average"), k)
set.seed(5)
s <- vegsoup:::.predregionSplit(rep(1:12, 5))
r <- predregion(x, k = 2, region = rep(1:12, 5), nitr = 1, method = f, seed = 5)
D <- as.matrix(as.dist(x))
p <- lapply(s, function (i) f(as.dist(D[i, i]), NULL, 2))
q <- sapply(1:2, function (g) {
	o <- 3 - g
	#	squared distance to centroids
	d <- sapply(1:2, function (j) {
		y <- s[[o]][p[[o]] == j]
		rowMeans(D[s[[g]], y, drop = FALSE]^2) - sum(D[y, y]^2) / (2 * length(y)^2)
	})
	a <- max.col(-d, "first")
	c(min(sapply(1:2, function (j) {
		n <- table(a[p[[g]] == j])
		sum(n * (n - 1)) / (sum(n) * (sum(n) - 1))
	}), na.rm = TRUE), rand(as.vector(p[[g]]), a))
})
stopifnot(all.equal(rowMeans(q), unlist(r$strength[2, c("strength", "rand")], use.names = FALSE)))

#	regions are never divided, halves are balanced
set.seed(1)
for (i in 1:20) {
	g <- sample(8, 80, TRUE)
	h <- vegsoup:::.predregionSplit(as.integer(factor(g)))
	stopifnot(identical(sort(unlist(h)), 1:80), length(intersect(g[h[[1]]], g[h[[2]]])) == 0)
	stopifnot(abs(diff(lengths(h))) <= max(table(g)))
}

#	a group of a single region is found in random halves, but not in other regions
x <- simsoup(size = c(30, 70), separation = 0.4, seed = 1)
g <- ifelse(partitioning(x) == 1, 1, rep(2:11, 10))
stopifnot(predstrength(x, k = 3, nitr = 6, method = "ward", seed = 1)$k == 2)
r <- predregion(x, k = 3, region = g, nitr = 6, method = "ward", seed = 1)
stopifnot(r$k == 1, r$strength$rand[2] < 0.3)
#	region from sites data
x$valley <- g
stopifnot(identical(r, predregion(x, k = 3, region = "valley", nitr = 6, method = "ward", seed = 1)))
print(r)
plot(r)

#	cells of a grid
xy <- cbind(c(0, 0.1, 50, 50.1), c(0, 0.1, 0, 0.1))
for (i in 1:10) {
	p <- vegsoup:::.predregionCells(xy, 20)
	stopifnot(all(p[1:2] != p[3]), all(p[1:2] != p[4]))
}
#	distances in km
data(windsfeld)
xy <- vegsoup:::.predregionCoordinates(windsfeld)
d <- as.vector(sf::st_distance(vegsoup:::.geometry(windsfeld)[1], vegsoup:::.geometry(windsfeld)[101])) / 1000
stopifnot(all.equal(as.vector(dist(xy[c(1, 101), ])), d, tolerance = 0.01))
r <- predregion(windsfeld, k = 3, size = 0.1, nitr = 2, seed = 1)
stopifnot(identical(r, predregion(windsfeld, k = 3, size = 0.1, nitr = 2, seed = 1)))
stopifnot(r$size == 0.1, r$regions > 4)

#	errors
e <- function (...) inherits(try(predregion(...), silent = TRUE), "try-error")
stopifnot(e(windsfeld, k = 3), # a single cell
	e(windsfeld, size = 0), e(windsfeld, region = 1:3), e(windsfeld, region = "abc"),
	e(windsfeld, region = c(NA, 2:101)), e(windsfeld, region = rep(1:3, length.out = 101)),
	e(x, k = 3), e(x, k = 1, region = g))
