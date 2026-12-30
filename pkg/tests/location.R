#	random starts and location of plots, optpred() and argument alpha of VegsoupPartition()

require(vegsoup)

f <- vegsoup:::.optpred
g <- vegsoup:::.optpredStarts
W <- vegsoup:::.neighbourWeights
error <- function (...) inherits(try(..., silent = TRUE), "try-error")

data(windsfeld)
x <- windsfeld[c(1:12, 40:51, 80:91), ]
m <- as.logical(x)
p <- rep(1:3, length.out = nrow(m))

#	weights: symmetric, no gain for a single partition
set.seed(1)
G <- as.matrix(dist(matrix(runif(2 * nrow(m), 0, 30), ncol = 2)))
w <- W(G, 10)
stopifnot(isSymmetric(unname(w)), abs(sum(w)) < 1e-8)
#	plots without coordinates have no neighbours
H <- G
H[3, ] <- H[, 3] <- NA
stopifnot(W(H, 10)[3, ] == 0, all.equal(unname(W(H, 10)[-3, -3]), unname(W(G[-3, -3], 10))))

#	sum over pairs, in plain R
s <- 0
for (i in 2:nrow(m)) for (j in 1:(i - 1)) if (p[i] == p[j]) s <- s + w[i, j]
stopifnot(all.equal(s, vegsoup:::.sumWeights(w, p)))

#	weights of zero do not change anything
stopifnot(identical(f(m, p), f(m, p, W = 0 * w)))

#	no reassignment of a single plot is better, with location
w <- 10 * w
o <- f(m, p, W = w)
stopifnot(any(o$clustering != f(m, p)$clustering))
a <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 20, 40, 100)
n <- nrow(m)
#	likelihood of a partition for fixed shrinkage
lik <- function (q, a) sum(sapply(seq_len(n), function (i) {
	y <- m[-i, , drop = FALSE]
	z <- (colSums(y) + 0.5) / n
	y <- y[q[-i] == q[i], , drop = FALSE]
	z <- (colSums(y) + a * z) / (nrow(y) + a)
	sum(log(ifelse(m[i, ], z, 1 - z)))
}))
total <- function (q) lik(q, o$shrink) + vegsoup:::.sumWeights(w, q)
best <- total(o$clustering)
for (i in seq_len(n)) {
	for (j in setdiff(1:3, o$clustering[i])) {
		q <- o$clustering
		q[i] <- j
		stopifnot(total(q) <= best + 1e-6)
	}
}

#	random starts: never worse, reproducible, the first one is the partition itself
set.seed(1)
r <- g(m, p, nstart = 10)
stopifnot(length(r$total) == 11, all.equal(r$total[1], f(m, p)$score))
stopifnot(all.equal(r$score, max(r$total)), all.equal(f(m, r$clustering, maxitr = 0)$score, r$score))
stopifnot(identical(g(m, p)$clustering, f(m, p)$clustering))

#	numbers follow the partition of the start
stopifnot(vegsoup:::.matchNumbers(c(3, 3, 1, 1, 1, 2), c(1, 1, 2, 2, 3, 3)) == c(1, 1, 2, 2, 2, 3))
stopifnot(vegsoup:::.matchNumbers(c(2, 2, 2, 2), c(1, 1, 2, 3)) == 1)

#	a start that is stuck, groups are only found by random starts
y <- simsoup(60, 200, k = 3, separation = 0.9, seed = 2)
z <- VegsoupPartition(y, clustering = rep(1:3, length.out = 60))
o <- optpred(z, nstart = 10, seed = 1)
stopifnot(validObject(o), getK(o) == 3)
stopifnot(identical(names(partitioning(o)), rownames(y)))
stopifnot(identical(partitioning(o), partitioning(optpred(z, nstart = 10, seed = 1))))
stopifnot(rand(partitioning(o), partitioning(VegsoupPartition(y, k = 3, method = "ward"))) > 0.95)
#	the default does not use random numbers
set.seed(3); a <- .Random.seed
o <- optpred(z)
stopifnot(identical(a, .Random.seed))

#	names of partitions are kept
z <- VegsoupPartition(windsfeld, k = 4)
z <- VegsoupPartition(windsfeld, clustering = letters[partitioning(z)])
o <- optpred(z, nstart = 5, seed = 1, verbose = TRUE)
stopifnot(partitionNames(o) %in% letters[1:4], length(partitionNames(o)) == getK(o))

#	location by coordinates
o <- optpred(z, weight = 5, range = 0.1, verbose = TRUE)
stopifnot(validObject(o))
G <- vegsoup:::.kilometers(z)
stopifnot(dim(G) == nrow(z), !anyNA(G), max(G) < 50)
q <- f(as.logical(z), as.integer(partitioning(z)), W = 5 * W(G, 0.1))$clustering
stopifnot(rand(q, partitioning(o)) == 1)

#	mixture of dissimilarities and distances
d <- as.dist(windsfeld)
G <- vegsoup:::.kilometers(windsfeld)
a <- vegsoup:::.mixLocation(d, G, 0.3, 0.5)
b <- 1 - exp(-as.dist(G) / 0.5)
stopifnot(all.equal(as.vector(a), sqrt(0.7 * as.vector(d / max(d))^2 + 0.3 * as.vector(b / max(b))^2)))
stopifnot(attr(a, "Size") == nrow(windsfeld))
part <- function (...) partitioning(VegsoupPartition(windsfeld, k = 4, method = "ward", ...))
stopifnot(identical(part(), part(alpha = 0)))
stopifnot(rand(part(alpha = 0.3, range = 0.5), cutree(hclust(a, "ward.D2"), 4)) == 1)
stopifnot(rand(part(alpha = 1), cutree(hclust(as.dist(G), "ward.D2"), 4)) == 1)

#	arguments
z <- VegsoupPartition(windsfeld, k = 3)
stopifnot(error(optpred(z, nstart = -1)), error(optpred(z, weight = -1)), error(optpred(z, weight = 1, range = 0)))
stopifnot(error(part(alpha = 2)), error(part(alpha = 0.5, range = -1)))
stopifnot(error(VegsoupPartition(windsfeld, k = 3, method = "kmeans", alpha = 0.5)))
stopifnot(error(VegsoupPartition(windsfeld, clustering = partitioning(z), alpha = 0.5)))
stopifnot(error(vegsoup:::.mixLocation(dist(1:3), H[1:3, 1:3], 0.5)))
