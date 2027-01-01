#	expected values for fidelity measures, tables, distances and standardization
#	a small data set with clusters of unequal size, computed by hand or by independent code

require(vegsoup)

#	helper functions
equal <- function (x, y, tolerance = 1e-8) {
	isTRUE(all.equal(unname(as.matrix(x)), unname(as.matrix(y)),
		tolerance = tolerance, check.attributes = FALSE))
}

#	cc is present in all plots, aa is restricted to cluster 2
#	the first plot is not a member of cluster 1
abbr <- c("aa", "bb", "cc", "dd", "ee")
plot <- sprintf("p%02d", 1:10)
M <- matrix(c(
	10, 20,  0,  0,  0,  0,  0,  0,  0,  0,
	 0,  5, 30, 20, 10,  0,  0,  1,  0,  0,
	 1,  1,  1,  1,  1,  1,  1,  1,  1,  1,
	 0,  0,  3,  0,  0,  5, 10,  0, 20, 40,
	 0,  2,  0,  0,  4,  0,  8,  0,  0,  2),
	nrow = 10, dimnames = list(plot, abbr))
g <- c(2, 2, 1, 1, 1, 3, 3, 3, 3, 3)

i <- which(M > 0, arr.ind = TRUE)
i <- i[order(i[, 1], i[, 2]), ]
x <- species(data.frame(plot = plot[i[, 1]], abbr = abbr[i[, 2]],
	layer = "hl", cov = as.character(M[i]), stringsAsFactors = FALSE))
y <- new("Sites", data = data.frame(plot = plot,
	variable = "altitude", value = as.character(1:10 * 100)))
z <- taxonomy(data.frame(abbr = abbr, taxon = paste("Taxon", abbr)))
#	there are no coordinates
X <- suppressWarnings(Vegsoup(x, y, z, coverscale = Coverscale("percentage")))
P <- VegsoupPartition(X, k = 3, method = "external", clustering = g)

#	order of species in the object
o <- match(sub("@hl", "", colnames(X), fixed = TRUE), abbr)
M <- M[, o]
B <- (M > 0) * 1

#	species matrix
stopifnot(identical(rownames(X), plot), setequal(o, 1:5))
stopifnot(equal(as.numeric(X), M))
stopifnot(equal(as.logical(X), B))
stopifnot(as.array(X)[, abbr, 1] == M[, abbr])
stopifnot(partitioning(P) == g)

#	contingency, constancy and average cover of occurrences
#	colnames are those of the clusters, although plots are not in this order
n <- rbind(aa = c(0, 2, 0), bb = c(3, 1, 1), cc = c(3, 2, 5),
	dd = c(1, 0, 4), ee = c(1, 1, 2))
stopifnot(equal(contingency(P), n[o, ]))
stopifnot(colnames(contingency(P)) == 1:3)
stopifnot(equal(constancy(P), round(100 * n / rep(c(3, 2, 5), each = 5))[o, ]))
m <- rbind(aa = c(0, 15, 0), bb = c(20, 5, 1), cc = c(1, 1, 1),
	dd = c(3, 0, 18.75), ee = c(4, 2, 5))
stopifnot(equal(average(P)[, c("1", "2", "3")], m[o, ]))
#	number of plots and species for each cluster
stopifnot(equal(rectangles(P, plot = FALSE), cbind(c(3, 2, 5), c(4, 4, 4), 1:3)))

#	fidelity measures
#	c is the maximum abundance of a species in a plot
fid <- function (method, ...) {
	r <- suppressWarnings(fidelity(P, method = method, verbose = FALSE, ...))
	stopifnot(rownames(getStat(r)) == colnames(X), colnames(getStat(r)) == 1:3)
	getStat(r)
}
#	rows are species in order of abbr
ref <- function (...) matrix(c(...), ncol = 3, byrow = TRUE)[o, ]

#	values returned by function strassoc of package indicspecies, version 1.8.0
r <- list(
	r = ref(
		-0.3273,  1.0000, -0.5000,
		 0.6547,  0.0000, -0.6000,
		 0.0000,  0.0000,  0.0000,
		-0.2182, -0.5000,  0.6000,
		-0.0891,  0.1021,  0.0000),
	r.g = ref(
		-0.5000,  1.0000, -0.5000,
		 0.6183, -0.0951, -0.5232,
		 0.0000,  0.0000,  0.0000,
		-0.0648, -0.5510,  0.6158,
		-0.1118,  0.1277, -0.0160),
	cos = ref(
		0.0000, 1.0000, 0.0000,
		0.7746, 0.3162, 0.2000,
		0.5477, 0.4472, 0.7071,
		0.2582, 0.0000, 0.8000,
		0.2887, 0.3536, 0.4472),
	cos.g = ref(
		0.0000, 1.0000, 0.0000,
		0.7670, 0.3835, 0.1534,
		0.5774, 0.5774, 0.5774,
		0.3131, 0.0000, 0.7515,
		0.3002, 0.4502, 0.3602),
	r.ind = ref(
		-0.1151,  0.3517, -0.1759,
		 0.3533, -0.0826, -0.2578,
		 0.0000,  0.0000,  0.0000,
		-0.1660, -0.1454,  0.2685,
		-0.0139, -0.0239,  0.0319),
	r.ind.g = ref(
		-0.1622,  0.3244, -0.1622,
		 0.3324, -0.1355, -0.1970,
		 0.0000,  0.0000,  0.0000,
		-0.1364, -0.1678,  0.3042,
		-0.0066, -0.0263,  0.0329),
	s.ind = ref(
		0.0000, 0.3873, 0.0000,
		0.4264, 0.0435, 0.0055,
		0.0548, 0.0447, 0.0707,
		0.0196, 0.0000, 0.3798,
		0.0577, 0.0354, 0.1118),
	s.ind.g = ref(
		0.0000, 0.3873, 0.0000,
		0.4198, 0.0525, 0.0042,
		0.0577, 0.0577, 0.0577,
		0.0250, 0.0000, 0.3750,
		0.0641, 0.0480, 0.0961))
for (i in names(r)) {
	#	c is ignored by measures that are not individual based
	stopifnot(max(abs(fid(i, c = 100) - r[[i]])) < 0.00006)
}

#	indicator values, proportions computed from the tables above
N <- 10
Np <- rep(c(3, 2, 5), each = 5)
np <- n[o, ]
n.i <- rowSums(np)
A <- np / n.i
A.g <- (np / Np) / rowSums(np / Np)
stopifnot(equal(fid("A"), A))
stopifnot(equal(fid("A.g"), A.g))
stopifnot(equal(fid("B"), np / Np))
stopifnot(equal(fid("IndVal"), sqrt(A * np / Np)))
#	this one is not the square root
stopifnot(equal(fid("IndVal.g"), A.g * np / Np))
stopifnot(equal(Indval(P), fid("IndVal.g"), 1e-6))

#	measures derived from the 2 x 2 table of species and cluster
tab <- function (i, j) table(factor(M[, i] > 0, c(TRUE, FALSE)), factor(g == j, c(TRUE, FALSE)))
each <- function (f) t(sapply(1:5, function (i) sapply(1:3, function (j) f(tab(i, j)))))

#	Fisher test
fisher <- function (alternative) {
	each(function (x) fisher.test(x, alternative = alternative)$p.value)
}
stopifnot(equal(fid("Fisher"), fisher("greater")))
stopifnot(equal(fid("Fisher", alternative = "two.sided"), fisher("two.sided")))
for (i in c("greater", "less", "two.sided")) {
	stopifnot(equal(FisherTest(P, alternative = i), fisher(i)))
}
stopifnot(equal(FisherTest(fidelity(P, verbose = FALSE)), fisher("greater")))
#	values of the object, not computed again
stopifnot(equal(FisherTest(fidelity(P, alternative = "less", verbose = FALSE)), fisher("less")))

#	u values, corrected for continuity
d <- np - n.i * Np / N
d <- ifelse(abs(d) > 0.5, d - sign(d) * 0.5, 0)
u <- function (s) ifelse(s > 0, d / s, 0)
stopifnot(equal(fid("u.hyp"), u(sqrt(n.i * Np * (N - n.i) * (N - Np) / (N^2 * (N - 1))))))
stopifnot(equal(fid("u.binB"), u(sqrt(n.i * Np / N * (1 - Np / N)))))
stopifnot(equal(fid("u.binA"), u(sqrt(Np * n.i / N * (1 - n.i / N)))))

#	G statistic with Williams' correction
G <- function (x) {
	if (any(rowSums(x) == 0)) return(0)
	E <- outer(rowSums(x), colSums(x)) / sum(x)
	r <- 2 * sum(ifelse(x > 0, x * log(x / E), 0))
	q <- (sum(sum(x) / rowSums(x)) - 1) * (sum(sum(x) / colSums(x)) - 1)
	r / (1 + q / (6 * sum(x)))
}
stopifnot(equal(fid("g"), each(G)))
#	aa in cluster 2, observed 2 and 8, expected 0.4 and 6.4
stopifnot(all.equal(fid("g")["aa@hl", 2],
	2 * (2 * log(5) + 8 * log(1.25)) / (1 + 5.25^2 / 60)))

#	chi-square statistic with Yates' correction, Chytry et al. (2002) eq. 13
#	|N * np - n * Np| = 16 for aa in cluster 2
chi <- fid("chi")
stopifnot(all.equal(chi["aa@hl", 2], 10 * (16 - 5)^2 / (2 * 2 * 8 * 8)))
x <- tab(which(rownames(chi) == "bb@hl"), 1)
stopifnot(all.equal(chi["bb@hl", 1],
	unname(suppressWarnings(chisq.test(x, correct = TRUE))$statistic)))
#	not defined for species that are present in all plots
stopifnot(chi["cc@hl", ] == 0)

#	constancy ratio and total cover ratio, Willner et al. (2009)
#	value of a cluster divided by the highest value of the other clusters,
#	where constancy is at least 1 % and total cover at least 0.1 %
#	constancy: 0 100 0, 100 50 20, 100 100 100, 33.3 0 80, 33.3 50 40
stopifnot(equal(fid("CR"), ref(
	0, 100 / 1, 0,
	100 / 50, 50 / 100, 20 / 100,
	1, 1, 1,
	(100 / 3) / 80, 0, 80 / (100 / 3),
	(100 / 3) / 50, 50 / 40, 40 / 50)))
#	total cover: 0 15 0, 20 2.5 0.2, 1 1 1, 1 0 15, 1.33 1 2
stopifnot(equal(fid("TCR"), ref(
	0, 15 / 0.1, 0,
	20 / 2.5, 2.5 / 20, 0.2 / 20,
	1, 1, 1,
	1 / 15, 0, 15 / 1,
	(4 / 3) / 2, 1 / 2, 2 / (4 / 3))))
#	zero if the highest constancy is below 20 % or the highest total cover below 1 %
ratio <- function (x, method) {
	k <- factor(rep(1:2, c(6, 5)))
	r <- vegsoup:::.fidelityStat(as.matrix(x), k, method, NULL, 1, "greater")
	as.vector(r)
}
stopifnot(ratio(c(1, rep(0, 10)), "CR") == 0)
stopifnot(all.equal(ratio(c(rep(0, 6), 1, rep(0, 4)), "CR"), c(0, 20)))
stopifnot(ratio(c(5, rep(0, 10)), "TCR") == 0)
stopifnot(all.equal(ratio(c(12, rep(0, 10)), "TCR"), c(20, 0)))

#	standardised phi of target cluster and all other plots
phi <- function (x) {
	#	columns are weighted to 1/3 and 2/3 of all plots
	x <- t(t(x) / colSums(x)) * rep(c(1 / 3, 2 / 3), each = 2)
	r <- (x[1, 1] * x[2, 2] - x[1, 2] * x[2, 1]) /
		sqrt(prod(rowSums(x)) * prod(colSums(x)))
	ifelse(is.nan(r), 0, r)
}
stopifnot(equal(Phi(P), each(phi)))

#	a single group
for (i in c("r.g", "s.ind.g", "IndVal.g", "Fisher")) {
	stopifnot(equal(fid1 <- getStat(suppressWarnings(fidelity(P, method = i,
		group = 2, verbose = FALSE))), fid(i)[, 2]))
}

#	a single partition
stopifnot(all(FisherTest(VegsoupPartition(X, k = 1)) == 1))
stopifnot(all(getStat(fidelity(VegsoupPartition(X, k = 1), "B", verbose = FALSE)) == rowMeans(t(B))))

#	bootstrap confidence limits, compared to samples of plots
phi <- function (x, y) suppressWarnings(cor(x, y))
p.fisher <- function (x, y) phyper(sum(x & y) - 1, sum(y), sum(!y), sum(x), lower.tail = FALSE)
#	based on abundances
s.ind <- function (x, y) sum(x[y]) / sqrt(sum(x) * 100 * sum(y))
indval.g <- function (x, y, g) {
	m <- sapply(1:3, function (k) if (any(g == k)) mean(x[g == k]) else 0)
	mean(x[y])^2 / sum(m)
}
for (i in c("r", "Fisher", "s.ind", "IndVal.g")) {
	h <- switch(i, r = phi, Fisher = p.fisher, s.ind = s.ind, IndVal.g = indval.g)
	D <- if (i == "s.ind") M else B
	set.seed(1)
	f <- fidelity(P, method = i, c = 100, nboot = 20, alpha = 0.1, verbose = FALSE)
	set.seed(1)
	r <- replicate(20, {
		b <- sample(10, replace = TRUE)
		r <- sapply(1:3, function (k) if (i == "IndVal.g") apply(D[b, ], 2, h, y = g[b] == k, g = g[b])
			else apply(D[b, ], 2, h, y = g[b] == k))
		ifelse(is.na(r), 0, r)
	})
	r <- apply(r, 1:2, sort)
	stopifnot(equal(f@lowerCI, r[1, , ]), equal(f@upperCI, r[19, , ]))
}

#	distances of plots p02 and p03, abundances in order of abbr
#	20 5 1 0 2 and 0 30 1 3 0
d <- c(
	manhattan = 20 + 25 + 0 + 3 + 2,
	euclidean = sqrt(20^2 + 25^2 + 3^2 + 2^2),
	bray = 50 / 62,
	jaccard = 2 * (50 / 62) / (1 + 50 / 62),
	kulczynski = 1 - 0.5 * (6 / 28 + 6 / 34),
	canberra = (1 + 25 / 35 + 0 + 1 + 1) / 5)
for (i in names(d)) {
	x <- X
	vegdist(x) <- i
	r <- as.matrix(as.dist(x))
	stopifnot(identical(dimnames(r), list(plot, plot)))
	stopifnot(all.equal(r["p02", "p03"], d[[i]]))
	stopifnot(r == t(r), diag(r) == 0)
}

#	Bray-Curtis, compare all pairs
r <- outer(1:10, 1:10, Vectorize(function (i, j)
	sum(abs(M[i, ] - M[j, ])) / sum(M[i, ], M[j, ])))
x <- X
vegdist(x) <- "bray"
stopifnot(equal(as.matrix(as.dist(x)), r))
#	nearest neighbour
diag(r) <- NA
stopifnot(equal(nndist(x), apply(r, 1, min, na.rm = TRUE)))

#	standardization
stand <- list(
	pa = B,
	total = M / rowSums(M),
	max = t(t(M) / apply(M, 2, max)),
	normalize = M / sqrt(rowSums(M^2)),
	hellinger = sqrt(M / rowSums(M)),
	wisconsin = {
		x <- t(t(M) / apply(M, 2, max))
		x / rowSums(x)
	})
for (i in names(stand)) {
	x <- X
	decostand(x) <- i
	stopifnot(equal(as.numeric(x), stand[[i]]))
	#	distances use standardized data
	vegdist(x) <- "euclidean"
	stopifnot(equal(as.matrix(as.dist(x)), as.matrix(dist(stand[[i]]))))
	#	presence and absence are not affected
	stopifnot(equal(as.logical(x), B))
}
#	Hellinger distance
x <- X
decostand(x) <- "hellinger"
vegdist(x) <- "euclidean"
stopifnot(all.equal(as.matrix(as.dist(x))["p02", "p03"],
	sqrt(2 - 2 * (sqrt(5 * 30) + 1) / sqrt(28 * 34))))

#	a single plot is printed with separated species
x <- capture.output(show(X[1, ]))
stopifnot(any(grepl("Taxon aa (hl) 10, Taxon cc (hl) 1", x, fixed = TRUE)))

#	Bray-Curtis is the default dissimilarity, flexible beta the default clustering method
stopifnot(vegdist(X) == "bray", vegdist(bind(X[1, ], X[2, ])) == "bray")
data(windsfeld)
data(berchtesgaden)
data(barmstein)
stopifnot(vegdist(windsfeld) == "bray", vegdist(berchtesgaden) == "bray",
	vegdist(barmstein) == "bray")
p <- VegsoupPartition(windsfeld, k = 8)
stopifnot(p@partitioning.method == "flexible",
	identical(partitioning(p), partitioning(VegsoupPartition(windsfeld, k = 8, method = "flexible"))))
d <- vegan::vegdist(as.matrix(windsfeld), "bray")
stopifnot(all(partitioning(p) == cutree(cluster::agnes(d, method = "flexible",
	par.method = c(0.625, 0.625, -0.25, 0)), 8)))
