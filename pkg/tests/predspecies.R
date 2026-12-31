#	evaluation of partitions by held-out species

require(vegsoup)

data(windsfeld)
score <- vegsoup:::.predspeciesScore
split <- vegsoup:::.predspeciesSplit

#	scores in plain R, each plot is left out in turn
#	x: species used, y: species held out, p: partitions
loglik <- function (y, p, a) {
	n <- nrow(y)
	sum(sapply(seq_len(n), function (i) {
		z <- y[-i, , drop = FALSE]
		q <- (colSums(z) + 0.5) / n
		z <- z[p[-i] == p[i], , drop = FALSE]
		q <- (colSums(z) + a * q) / (nrow(z) + a)
		sum(log(ifelse(y[i, ] > 0, q, 1 - q)))
	}))
}
plain <- function (x, y, p) {
	n <- nrow(y)
	grid <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 20, 40, 100)
	a <- grid[which.max(sapply(grid, function (a) loglik(x, p, a)))]
	l <- sum(sapply(seq_len(n), function (i) {
		q <- (colSums(y[-i, ]) + 0.5) / n
		sum(log(ifelse(y[i, ] > 0, q, 1 - q)))
	}))
	d <- as.matrix(vegan::vegdist(y, "bray"))^2
	ss <- function (i) sum(as.dist(d[i, i])) / length(i)
	w <- sum(sapply(split.default(seq_len(n), p), ss))
	c(r2 = 1 - (w / (n - length(unique(p)))) / (ss(seq_len(n)) / (n - 1)),
		gain = 100 * (1 - loglik(y, p, a) / l))
}
x <- windsfeld[c(1:12, 40:51, 80:91), ]
m <- as.logical(x)
abbr <- splitAbbr(x)$abbr
set.seed(1)
s <- split(m, abbr)
u <- m[s$plots, s$species]
v <- m[s$plots, !s$species]
u <- u[, colSums(u) > 0]
v <- v[, colSums(v) > 0]
p <- rep(1:3, length.out = nrow(u))
stopifnot(all.equal(score(u, v, p), plain(u, v, p)))
#	partitions of a single plot, any numbers, and a species in all plots
p <- c(9, 4, rep(2:3, length.out = nrow(u) - 2))
stopifnot(all.equal(score(u, cbind(v, 1), p), plain(u, cbind(v, 1), p)))
#	a single partition explains nothing
stopifnot(all.equal(score(u, v, rep(1, nrow(u)))[["r2"]], 0))

#	all layers of a taxon are in the same half, halves are of equal size
stopifnot(tapply(s$species, abbr, function (i) length(unique(i))) == 1)
n <- length(unique(abbr))
stopifnot(length(unique(abbr[s$species])) == round(n / 2), anyDuplicated(abbr) > 0)

#	scores are those of partitions made with the functions of the package
f <- list(none = identity, optsil = optsil, remos = remos, optpred = optpred,
	betabinomial = function (x) optpred(x, criterion = "betabinomial"), opttdv = opttdv,
	gkv = function (x) optpred(x, criterion = "gkv"))
r <- predspecies(windsfeld, k = c(6, 3), method = c("flexible", "pam"), optimize = names(f),
	vegtrans = c("none", "^0.25"), nitr = 2, seed = 1, verbose = FALSE)
stopifnot(nrow(r$scores) == 2 * 2 * 2 * 7 * 2, !anyNA(r$scores), unique(r$scores$k) == c(3, 6))
m <- as.logical(windsfeld)
set.seed(1)
s <- split(m, splitAbbr(windsfeld)$abbr)
stopifnot(sum(s$plots) == r$plots[1])
y <- windsfeld[s$plots, s$species]
vegtrans(y) <- "^0.25"
y <- VegsoupPartition(y, k = 6, method = "pam")
u <- m[s$plots, s$species]
v <- m[s$plots, !s$species]
for (i in names(f)) {
	p <- partitioning(suppressMessages(f[[i]](y)))
	a <- subset(r$scores, split == 1 & k == 6 & method == "pam" & setting == "^0.25, bray" & optimize == i)
	stopifnot(nrow(a) == 1, a$groups == length(unique(p)), a$smallest == min(table(p)))
	stopifnot(all.equal(unlist(a[c("r2", "gain")]), score(u[, colSums(u) > 0], v[, colSums(v) > 0], p)))
}

#	reproducible, splits do not depend on methods, not even if these are random
a <- predspecies(windsfeld, k = 3, method = c("kmeans", "flexible"), nitr = 2, seed = 1, verbose = FALSE)
stopifnot(identical(a, predspecies(windsfeld, k = 3, method = c("kmeans", "flexible"), nitr = 2, seed = 1, verbose = FALSE)))
b <- subset(r$scores, k == 3 & method == "flexible" & optimize == "none" & setting == "bray")
stopifnot(all.equal(subset(a$scores, method == "flexible")$r2, b$r2))

#	summary compares within splits
s <- summary(r, reference = 2)$table
i <- function (o, k0) subset(r$scores, k == k0 & method == "flexible" & optimize == o & setting == "bray")
j <- which(s$k == 6 & s$method == "flexible" & s$optimize == "optpred" & s$setting == "bray")
d <- i("optpred", 6)$r2 - i("optsil", 6)$r2
stopifnot(all.equal(s$r2.diff[j], mean(d)), s$r2.better[j] == sum(d > 0))
stopifnot(all.equal(s$gain[j], mean(i("optpred", 6)$gain)), s$r2.diff[2] == 0, nrow(s) == 56)
print(r)
print(a)

#	Ward clustering of square roots of dissimilarities is method "wards"
ward <- function (Xd, k, ...) cutree(hclust(sqrt(Xd), method = "ward.D2"), k)
a <- predspecies(windsfeld, k = 4, method = list("wards", mine = ward), nitr = 1, verbose = FALSE)
stopifnot(a$scores$method == c("wards", "mine"), a$scores$r2[1] == a$scores$r2[2])

#	a single function, partitions that are not used
a <- predspecies(VegsoupPartition(windsfeld, k = 2), k = 4, method = ward, nitr = 1, verbose = FALSE)
print(a)

#	distinct groups are predicted, random partitions are not
x <- simsoup(60, 150, k = 3, separation = 0.5, seed = 1)
random <- function (Xd, k, ...) rep(seq_len(k), length.out = attr(Xd, "Size"))
a <- summary(predspecies(as(x, "Vegsoup"), k = 3, method = list("ward", random = random), seed = 1, verbose = FALSE))$table
stopifnot(a$r2[1] > 0.1, a$gain[1] > 5, abs(a$r2[2]) < 0.03, a$gain[2] < 0.5, a$r2.better[2] == 0)

#	a method that fails gives missing values
bad <- function (Xd, k, ...) stop("no")
a <- suppressWarnings(predspecies(windsfeld, k = 3, method = list("flexible", bad = bad), nitr = 1, verbose = FALSE))
stopifnot(is.na(a$scores$r2) == c(FALSE, TRUE))
print(a)

#	errors
error <- function (...) inherits(try(predspecies(..., verbose = FALSE), silent = TRUE), "try-error")
stopifnot(error(1), error(windsfeld, k = 1), error(windsfeld, k = 200), error(windsfeld, nitr = 0),
	error(windsfeld, method = "external"), error(windsfeld, optimize = "other"))
stopifnot(inherits(try(summary(r, reference = 999), silent = TRUE), "try-error"))
