#	prediction strength

require(vegsoup)

data(windsfeld)
x <- windsfeld
vegdist(x) <- "euclidean"
X <- as.matrix(x)
n <- nrow(X)

#	definition by pairs of plots and explicit centroids
ward <- function (Xd, X, k) cutree(hclust(dist(X), "ward.D2"), k)
f <- function (k, nitr) {
	sapply(seq_len(nitr), function (i) {
		s <- sample(n)
		h <- list(s[1:(n %/% 2)], s[-(1:(n %/% 2))])
		p <- lapply(h, function (h) ward(X = X[h, ], k = k))
		mean(sapply(1:2, function (g) {
			y <- X[h[[3 - g]], ]
			m <- sapply(1:k, function (j) colMeans(y[p[[3 - g]] == j, , drop = FALSE]))
			a <- apply(X[h[[g]], ], 1, function (z) which.min(colSums((m - z)^2)))
			min(sapply(1:k, function (j) {
				i <- which(p[[g]] == j)
				if (length(i) < 2) return(1)
				i <- combn(i, 2)
				mean(a[i[1, ]] == a[i[2, ]])
			}))
		}))
	})
}
for (k in c(2, 6)) {
	set.seed(3)
	a <- f(k, 4)
	r <- predstrength(x, k = k, nitr = 4, seed = 3, method = ward)
	stopifnot(all.equal(a, r$iterations[, k]))
}
stopifnot(all.equal(r$strength$strength, colMeans(r$iterations)), r$method == "FUN")
stopifnot(identical(dimnames(r$plots), list(rownames(x), as.character(1:6))))
stopifnot(r$plots >= 0 | is.na(r$plots), r$plots <= 1 | is.na(r$plots))

#	strength of plots
s <- vegsoup:::.predstrength(c(1, 1, 1, 2, 2, 3), c(5, 5, 6, 6, 6, 5))
stopifnot(all.equal(s, c(0.5, 0.5, 0, 1, 1, NA)))
stopifnot(all.equal(vegsoup:::.predstrengthMin(s, c(1, 1, 1, 2, 2, 3)), 1 / 3))

#	distinct groups are found, a single one is not divided
y <- simsoup(60, 200, k = 3, separation = 0.9, seed = 2)
r <- predstrength(y, k = 6, nitr = 5, seed = 1)
stopifnot(r$k == 3, r$strength$strength[3] > 0.95)
y <- simsoup(60, 200, k = 1, seed = 1)
stopifnot(predstrength(y, k = 4, nitr = 5, seed = 1)$k == 1)

#	all methods, reproducible
for (m in c("flexible", "ward", "pam", "kmeans", "optpart", "wards", "fanny", "FCM", "KM")) {
	r <- predstrength(windsfeld, k = 3, nitr = 2, method = m, seed = 1)
	stopifnot(identical(r, predstrength(windsfeld, k = 3, nitr = 2, method = m, seed = 1)))
	stopifnot(r$strength$k == 1:3, r$strength$strength[1] == 1, r$k %in% 1:3)
}
#	an existing partitioning is ignored
r <- predstrength(windsfeld, k = 3, nitr = 1, seed = 1)
stopifnot(identical(r, predstrength(VegsoupPartition(windsfeld, k = 5), k = 3, nitr = 1, seed = 1)))
stopifnot(is.na(r$strength$se))
print(r)
plot(r)
plot(predstrength(windsfeld, k = 3, nitr = 2))

#	k is limited, errors
r <- suppressWarnings(predstrength(windsfeld[1:9, ], k = 9, nitr = 2))
stopifnot(nrow(r$strength) == 3)
e <- function (...) inherits(try(predstrength(...), silent = TRUE), "try-error")
stopifnot(e(X), e(x, k = 1), e(x, nitr = 0), e(x, method = "external"), e(x, method = 1),
	e(x, cutoff = 2), e(x[1:5, ]), e(x, k = 2, method = function (Xd, X, k) c(a = 1)))
