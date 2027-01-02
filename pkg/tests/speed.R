#	fast versions of basic functions give the same results as straightforward code

suppressMessages(require(vegsoup))

data(windsfeld)
x <- windsfeld
X <- species(species(x))
al <- paste(X$abbr, X$layer, sep = "@")

#	names of species in layers, and the matrix
n <- unlist(lapply(layers(x), function (l) unique(al[X$layer == l])))
stopifnot(identical(colnames(x), n), ncol(x) == length(n))
m <- matrix("0", nrow(x), ncol(x), dimnames = list(unique(X$plot), n))
m[cbind(X$plot, al)] <- X$cov
stopifnot(identical(as.character(x), m))
stopifnot(identical(as.logical(x), (m != "0") * 1L))

#	array and data frame of species in layers
a <- as.array(x, "character")
stopifnot(identical(a[as.matrix(X[, 1:3])], X$cov), sum(a != "0") == nrow(X))
s <- shapeSpecies(x)
stopifnot(!anyDuplicated(s[, 1:2]), sum(s[, -(1:2)] != "") == nrow(X))
i <- match(paste(X$plot, X$abbr), paste(s$plot, s$abbr))
stopifnot(identical(as.matrix(s)[cbind(i, match(X$layer, names(s)))], X$cov))

#	the same number of records in each layer
d <- data.frame(
	plot = rep(c("p1", "p2"), each = 3),
	abbr = c("c", "a", "b", "c", "d", "a"),
	layer = c("hl", "sl", "sl", "hl", "hl", "sl"), cov = "1")
y <- Vegsoup(species(d), sites(data.frame(plot = c("p1", "p2"), variable = "v", value = 1)),
	taxonomy(data.frame(abbr = letters[1:4], taxon = letters[1:4])), Coverscale("percentage"))
stopifnot(identical(colnames(y), c("a@sl", "b@sl", "c@hl", "d@hl")), sum(as.logical(y)) == 6)

#	duplicates are still found
r <- suppressMessages(species(rbind(d, d[2, ])))
stopifnot(identical(species(r), species(species(d))))

#	summaries of partitions
p <- VegsoupPartition(x, method = "external", clustering = rep(1:5, length.out = nrow(x)))
g <- partitioning(p)
L <- as.logical(p)
M <- as.matrix(p)
f <- function (m, FUN) sapply(1:5, function (i) apply(m[g == i, ], 2, FUN))
stopifnot(all(contingency(p) == f(L, sum)))
b <- f(M, sum) / f(L, sum)
b[is.na(b)] <- 0
stopifnot(all.equal(unname(average(p)), unname(b)))
b <- f(M, function (x) if (any(x > 0)) median(x[x > 0]) else NA)
stopifnot(all.equal(unname(quantile(p)[, , 3]), unname(b)))
s <- spread(p)
stopifnot(identical(names(s), colnames(p)))
stopifnot(identical(s[[10]], g[L[, 10] > 0]))
stopifnot(all(partitioningMatrix(p) == outer(g, 1:5, "==")))

#	collapse of layers
y <- layers(x, collapse = "0l", aggregate = "max")
b <- as.matrix(y)
i <- match(sub("@.*$", "", colnames(x)), sub("@.*$", "", colnames(y)))
M <- as.matrix(x)
stopifnot(all(b == sapply(seq_len(ncol(y)), function (j) apply(M[, i == j, drop = FALSE], 1, max))))
