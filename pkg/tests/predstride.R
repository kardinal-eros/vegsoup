#	gain in prediction of species lists compared with random data

require(vegsoup)

path <- vegsoup:::.predstride.path
tables <- vegsoup:::.predstride.tables
curveball <- vegsoup:::.curveball
optpred0 <- vegsoup:::.optpred

data(windsfeld)
m <- as.logical(windsfeld)
x <- t(m)
storage.mode(x) <- "integer"
x <- x[rowSums(x) > 0, ]
tab <- tables(x)

#	same criterion as optpred, and no better partition is reached from the result
r <- path(x, 1:6, tab, back = TRUE)
for (k in 1:6) {
	o <- optpred0(t(x), r$part[, k])
	stopifnot(all.equal(o$start, r$score[k]))
	stopifnot(o$clustering == r$part[, k])
}
#	a further start is used, and the search in both directions is not worse
s <- path(x, 3:4, tab, start = r$part[, 3])
stopifnot(s$score[1] >= r$score[3] - 1e-6)
stopifnot(r$score >= path(x, 1:6, tab)$score - 1e-6)

#	random data keep species numbers of plots and frequencies in partitions
set.seed(1)
p <- r$part[, 4]
y <- curveball(x, p)
stopifnot(y %in% 0:1, any(y != x))
stopifnot(colSums(y) == colSums(x))
stopifnot(rowsum(t(y), p) == rowsum(t(x), p))
#	nothing to exchange in partitions of a single plot
stopifnot(curveball(x, seq_len(ncol(x))) == x)

#	distinct groups are found, further ones are not better than random
g <- rep(1:3, c(20, 12, 8))
y <- sapply(1:60, function (i) runif(40) < ifelse(g == i %% 3 + 1, 0.8, 0.1))
y <- t(y)
storage.mode(y) <- "integer"
tab <- tables(y)
r <- path(y, 1:4, tab, back = TRUE)
s <- table(g, r$part[, 3])
stopifnot(rowSums(s > 0) == 1, colSums(s > 0) == 1)
gain <- diff(r$score)
random <- sapply(1:3, function (i) replicate(19,
	diff(path(curveball(y, r$part[, i]), c(i, i + 1L), tab, r$part[, i])$score)))
stopifnot(gain[1] > max(random[, 1]), gain[2] > max(random[, 2]))
stopifnot(gain[3] < max(random[, 3]))

#	user function
r <- predstride(windsfeld, k = 4, nitr = 5, seed = 1, verbose = FALSE)
stopifnot(identical(r, predstride(windsfeld, k = 4, nitr = 5, seed = 1, verbose = FALSE)))
#	the number of cores has no influence, and the random number generator goes on
if (.Platform$OS.type != "windows") {
	stopifnot(identical(r, predstride(windsfeld, k = 4, nitr = 5, seed = 1, verbose = FALSE, mc.cores = 2)))
}
a <- predstride(windsfeld, k = 2, nitr = 5, verbose = FALSE)
b <- predstride(windsfeld, k = 2, nitr = 5, verbose = FALSE)
stopifnot(a$gain$random != b$gain$random)
stopifnot(inherits(try(predstride(windsfeld, k = 2, mc.cores = 0), silent = TRUE), "try-error"))
stopifnot(r$gain$k == 2:4, r$gain$p.value >= 1 / 6, r$gain$p.value <= 1)
stopifnot(all.equal(r$gain$gain, diff(r$score)))
stopifnot(identical(rownames(r$partitioning), rownames(windsfeld)))
stopifnot(getK(VegsoupPartition(windsfeld, clustering = r$partitioning[, 3])) == 3)
print(r)
plot(r)
plot(r, log = "")

stopifnot(inherits(try(predstride(windsfeld, k = 1), silent = TRUE), "try-error"))
r <- suppressWarnings(predstride(windsfeld[1:5, ], k = 9, nitr = 2, verbose = FALSE))
stopifnot(ncol(r$partitioning) == 4)
