#	order of layers and cumulative abundance profiles, decostand(x) <- "cap"
library(vegsoup)

quiet <- function (x) suppressMessages(suppressWarnings(x))

#	the order of layers is defined centrally, from top to bottom
f <- vegsoup:::.orderLayers
stopifnot(identical(f(c("ml", "hl", "tl2", "sl", "tl1")), c("tl1", "tl2", "sl", "hl", "ml")))
stopifnot(identical(f(c("hl", "wl", "tl10", "tl2")), c("tl2", "tl10", "wl", "hl")))
l <- c("tl0", "tl1", "tl2", "tl3", "sl1", "sl2", "hl", "nl", "ul", "ml", "ll")
stopifnot(identical(f(rev(l)), l), identical(f(sort(l)), l))
stopifnot(identical(f(c("fl", "cl")), c("cl", "fl")))
l <- c("E3", "E2", "E1", "E1n", "E1s", "E0")
stopifnot(identical(f(rev(l)), l))
l <- c("E3d", "E3g", "E3b", "E3a", "E2b", "E2a", "E1g", "E1b", "E1a", "E0m", "E0l", "E0a")
stopifnot(identical(f(rev(l)), l))
stopifnot(all(sub("[0-9]+$", "", vegsoup:::.LAYERS.MUCINA) %in% vegsoup:::.LAYERS))
#	other names keep their order
stopifnot(identical(f(c("hl", "x", "tl")), c("hl", "x", "tl")), identical(f("0l"), "0l"))

data(windsfeld)
data(barmstein)
data(berchtesgaden)
for (x in list(windsfeld, barmstein, berchtesgaden)) stopifnot(identical(layers(x), f(layers(x))))

#	independent of the order in the data
s <- data.frame(plot = c("a", "a", "a", "b", "b"), abbr = c("s1", "s1", "s2", "s1", "s2"),
	layer = c("hl", "tl1", "hl", "tl1", "sl"), cov = c("1", "50", "5", "50", "10"))
y <- data.frame(plot = c("a", "b"), variable = "v", value = c("1", "2"))
z <- data.frame(abbr = c("s1", "s2"), taxon = c("S one", "S two"))
x <- quiet(Vegsoup(s, y, z, coverscale = "percentage"))
stopifnot(identical(layers(x), c("tl1", "sl", "hl")))
stopifnot(identical(layers(bind(windsfeld[1:2, ], windsfeld[90:101, ])),
	layers(windsfeld)[layers(windsfeld) %in% layer(windsfeld[c(1:2, 90:101), ])]))

#	sums continue in the layers below
decostand(x) <- "cap"
m <- as.numeric(x)
e <- rbind(a = c(50, 50, 0, 51, 5), b = c(50, 50, 10, 50, 10))
colnames(e) <- c("s1@tl1", "s1@sl", "s2@sl", "s1@hl", "s2@hl")
stopifnot(setequal(colnames(m), colnames(e)), all.equal(m[, colnames(e)], e))
#	occurrences don't change
stopifnot(identical(dim(as.logical(x)), dim(x)), sum(as.logical(x)) == 5)

#	the same as function CAP of package vegclust
reference <- function (x) {
	a <- as.array(x)[, , rev(f(layers(x))), drop = FALSE]
	s <- lapply(rownames(x), function (i) {
		matrix(a[i, , ], dim(a)[2], dim(a)[3], dimnames = dimnames(a)[2:3])
	})
	class(s) <- c("stratifiedvegdata", "list")
	s <- vegclust::CAP(s)
	n <- as.vector(outer(dimnames(a)[[2]], dimnames(a)[[3]], paste, sep = "@"))
	r <- t(sapply(unclass(s), as.vector))
	dimnames(r) <- list(rownames(x), n)
	r[, colSums(r) > 0]
}
for (x in list(windsfeld, barmstein)) {
	r <- reference(x)
	y <- x
	decostand(y) <- "cap"
	m <- as.numeric(y)
	stopifnot(setequal(colnames(m), colnames(r)), all.equal(m, r[, colnames(m)]))
	stopifnot(all(colnames(x) %in% colnames(m)), identical(as.logical(x), as.logical(y)))
	#	the order set by the user has no effect
	layers(y) <- rev(layers(y))
	stopifnot(all.equal(as.numeric(y)[, colnames(m)], m))
	#	further methods are applied afterwards
	decostand(y) <- c("cap", "total")
	stopifnot(all.equal(as.numeric(y)[, colnames(m)], m / rowSums(m), check.attributes = FALSE))
}

#	methods that give a result for each species in a layer
x <- windsfeld[c(1:30, 72:101), ]
decostand(x) <- "cap"
p <- quiet(VegsoupPartition(x, k = 3))
n <- colnames(p)
stopifnot(identical(rownames(average(p)), n), identical(rownames(quantile(p)), n))
stopifnot(identical(rownames(quiet(vegsoup:::Fivenum(p))), n))
stopifnot(identical(rownames(getStat(quiet(fidelity(p, method = "r.ind", verbose = FALSE)))), n))
for (i in c("dca", "ward", "packed")) {
	stopifnot(setequal(colnames(quiet(seriation(x, method = i))), n))
}

#	profiles of new plots cover all layers
y <- as(p, "Vegsoup")
for (i in rownames(x)[c(1, which(x$tcov1 > 0 | x$tcov2 > 0))]) {
	m <- vegsoup:::.predictMatrix(y, windsfeld[i, ])
	stopifnot(all.equal(m[nrow(m), ], m[i, ]))
}

#	R mode names layers correctly
p <- VegsoupPartition(windsfeld, k = 3)
r <- contingency(p, mode = "R")
stopifnot(identical(colnames(r), layers(p)))
n <- sub(".*@", "", colnames(p))
for (l in layers(p)) {
	stopifnot(all(r[, l] == rowSums(as.logical(p)[, n == l, drop = FALSE])))
}
