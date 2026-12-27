#	regression tests for errors in Vegsoup() and basic methods
#	random numbers must not be used before stable() is tested!
require(vegsoup)

fails <- function (x, pattern) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(pattern, r)
}

data(barmstein)

#	stable() leaves the random number generator as it was
prt <- VegsoupPartition(barmstein, k = 2, method = "flexible")
if (exists(".Random.seed", globalenv())) rm(".Random.seed", envir = globalenv())
capture.output(r1 <- stable(prt, nitr = 3))
stopifnot(!exists(".Random.seed", globalenv()))
set.seed(1)
seed <- .Random.seed
capture.output(r2 <- stable(prt, nitr = 3))
stopifnot(identical(seed, .Random.seed), identical(r1, r2))

#	helper objects, plots of species and sites are not in the same order
species <- data.frame(plot = c("p2", "p2", "p1"), abbr = c("s1", "s2", "s1"),
	layer = "hl", cov = c("1", "2a", "+"))
taxonomy <- data.frame(abbr = c("s1", "s2"), taxon = c("S one", "S two"))
lnglat <- data.frame(plot = c("p1", "p2"),
	variable = rep(c("longitude", "latitude"), each = 2),
	value = c("13", "14", "47", "48"))
soup <- function (y, ...) {
	Vegsoup(species, new("Sites", data = y), taxonomy,
		coverscale = "braun.blanquet", ...)
}
inline <- function (x) {
	p <- rownames(x)
	stopifnot(identical(p, c("p2", "p1")))
	stopifnot(identical(rownames(sites(x)), p))
	stopifnot(identical(SpatialPointsVegsoup(x)$plot, p))
	stopifnot(identical(rownames(coordinates(x)), p))
}

#	missing and empty values in sites
x <- soup(rbind(lnglat, data.frame(plot = c("p1", "p2", "p1", "p2"),
	variable = c("expo", "expo", "slope", "slope"), value = c("N", NA, "", "5"))))
inline(x)
stopifnot(identical(x$expo, c(NA, "N")), identical(x$slope, c(5L, NA)))
stopifnot(all.equal(unname(coordinates(x)), cbind(c(14, 13), c(48, 47))))

#	nothing but coordinates, for all or some of the plots
x <- soup(lnglat)
inline(x)
stopifnot(identical(dim(sites(x)), c(2L, 0L)))
stopifnot(identical(dim(x[1, ]), c(1L, 2L)))
x <- soup(rbind(lnglat, data.frame(plot = "p1", variable = "expo", value = "N")))
inline(x)
stopifnot(identical(x$expo, c(NA, "N")))

#	argument sp.points
expo <- data.frame(plot = c("p1", "p2"), variable = "expo", value = c("N", "S"))
pt <- sp::SpatialPointsDataFrame(cbind(x = c(10, 11), y = c(50, 51)),
	data.frame(plot = c("p1", "p2")), proj4string = sp::CRS("EPSG:4326"))
x <- soup(expo, sp.points = pt)
inline(x)
stopifnot(all.equal(unname(coordinates(x)), cbind(c(11, 10), c(51, 50))))
y <- soup(expo, sp.points = sf::st_as_sf(pt))
stopifnot(all.equal(x, y))
stopifnot(fails(soup(expo, sp.points = pt, sp.polygons = 1), "sp.polygons is defunct"))
#	coordinate reference system of points is retained
pt2 <- sp::SpatialPointsDataFrame(cbind(c(400000, 400100), c(5200000, 5200100)),
	data.frame(plot = c("p1", "p2")), proj4string = sp::CRS("EPSG:32633"))
x <- soup(expo, sp.points = pt2)
inline(x)
stopifnot(sf::st_crs(x@sites) == sf::st_crs(32633))
stopifnot(fails(soup(expo, sp.points = pt[1, ]), "no entry for plot p2"))
stopifnot(fails(soup(expo, sp.points = 1), "class sf"))

#	coordinates<- with two and three dimensions
x <- barmstein
x$X <- 1:6
x$Y <- 11:16
x$Z <- 21:26
y <- x
coordinates(y) <- ~X+Y
stopifnot(all.equal(unname(coordinates(y)), unname(cbind(1:6, 11:16))))
stopifnot(identical(setdiff(names(x), names(y)), c("X", "Y")))
y <- x
coordinates(y) <- ~X+Y+Z
stopifnot(all.equal(unname(coordinates(y)), unname(cbind(1:6, 11:16, 21:26))))
stopifnot(identical(setdiff(names(x), names(y)), c("X", "Y", "Z")))

#	NAs are not allowed for plots and species
stopifnot(fails(barmstein[, c(1, NA)], "NAs not allowed"))
stopifnot(fails(barmstein[c(1, NA), ], "NAs not allowed"))

#	arrays have a dimension for layers
a <- as.array(barmstein)
stopifnot(identical(dimnames(a)$layer, layers(barmstein)))
x <- barmstein[, grep("@hl$", colnames(barmstein))]
b <- as.array(x)
stopifnot(length(dim(b)) == 3, identical(dimnames(b)$layer, "hl"))
stopifnot(all(b[, , "hl"] == a[rownames(b), colnames(b), "hl"]))
#	there is nothing to accumulate with a single layer
decostand(x) <- "cap"
stopifnot(all.equal(unname(as.matrix(x)), unname(as.matrix(barmstein)[, colnames(x)])))

#	removing standardization recomputes with the same method
x <- barmstein
decostand(x) <- "pa"
y <- x
decostand(y) <- NULL
for (i in c("ward", "flexible", "pam", "wards")) {
	prt <- VegsoupPartition(x, k = 3, method = i)
	decostand(prt) <- NULL
	stopifnot(is.null(decostand(prt)), prt@partitioning.method == i)
	stopifnot(identical(partitioning(prt),
		partitioning(VegsoupPartition(y, k = 3, method = i))))
}

#	external partitions and a single cluster remain as they are
prt <- VegsoupPartition(x, clustering = c(1, 1, 2, 2, 3, 3))
cl <- partitioning(prt)
decostand(prt) <- NULL
stopifnot(identical(partitioning(prt), cl), prt@partitioning.method == "external")
prt <- VegsoupPartition(x, k = 1)
decostand(prt) <- NULL
stopifnot(getK(prt) == 1)

#	functions are not stored, thus partitions can't be recomputed
prt <- VegsoupPartition(x, k = 2, method = function (Xd, X, k) cutree(hclust(Xd), k))
cl <- partitioning(prt)
r <- tryCatch(decostand(prt) <- NULL, warning = conditionMessage)
stopifnot(grepl("not recomputed", r))
suppressWarnings(decostand(prt) <- NULL)
stopifnot(identical(partitioning(prt), cl), is.null(decostand(prt)))

#	the same applies if standardization or dissimilarity are replaced
quiet <- function (expr) suppressMessages(expr)
x <- barmstein
for (i in c("ward", "flexible", "pam", "wards")) {
	prt <- VegsoupPartition(x, k = 3, method = i)
	quiet(decostand(prt) <- c("hellinger", "standardize"))
	quiet(vegdist(prt) <- "manhattan")
	y <- x
	decostand(y) <- c("hellinger", "standardize")
	vegdist(y) <- "manhattan"
	stopifnot(prt@partitioning.method == i)
	stopifnot(identical(partitioning(prt),
		partitioning(VegsoupPartition(y, k = 3, method = i))))
}

for (prt in list(VegsoupPartition(x, clustering = c(1, 1, 2, 2, 3, 3)),
	VegsoupPartition(x, k = 1))) {
	cl <- partitioning(prt)
	m <- prt@partitioning.method
	decostand(prt) <- "pa"
	vegdist(prt) <- "manhattan"
	stopifnot(identical(partitioning(prt), cl), prt@partitioning.method == m)
	stopifnot(decostand(prt) == "pa", vegdist(prt) == "manhattan")
}

prt <- VegsoupPartition(x, k = 2, method = function (Xd, X, k) cutree(hclust(Xd), k))
cl <- partitioning(prt)
for (r in list(
	tryCatch(decostand(prt) <- "pa", warning = conditionMessage),
	tryCatch(vegdist(prt) <- "manhattan", warning = conditionMessage))) {
	stopifnot(grepl("not recomputed", r))
}
suppressWarnings(decostand(prt) <- "pa")
suppressWarnings(vegdist(prt) <- "manhattan")
stopifnot(identical(partitioning(prt), cl))
stopifnot(decostand(prt) == "pa", vegdist(prt) == "manhattan")

#	nothing to do if the method is unchanged
prt <- VegsoupPartition(x, k = 2)
r <- tryCatch(vegdist(prt) <- vegdist(prt), message = conditionMessage)
stopifnot(!grepl("recomputed", r))

#	individual based fidelity depends on standardization
prt <- VegsoupPartition(x, clustering = c(1, 1, 2, 2, 3, 3))
fid <- fidelity(prt, method = "r.ind.g", verbose = FALSE)
r <- tryCatch(decostand(fid) <- "pa", warning = conditionMessage)
stopifnot(grepl("fidelity values", r))

#	fidelity values are dropped if the partition is recomputed
prt <- VegsoupPartition(x, k = 3, method = "ward")
fid <- quiet(fidelity(prt, verbose = FALSE))
r <- fid
quiet(decostand(r) <- "pa")
y <- x
decostand(y) <- "pa"
stopifnot(class(r) == "VegsoupPartition", decostand(r) == "pa")
stopifnot(identical(partitioning(r),
	partitioning(VegsoupPartition(y, k = 3, method = "ward"))))
r <- fid
quiet(vegdist(r) <- "manhattan")
y <- x
vegdist(y) <- "manhattan"
stopifnot(class(r) == "VegsoupPartition", vegdist(r) == "manhattan")
stopifnot(identical(partitioning(r),
	partitioning(VegsoupPartition(y, k = 3, method = "ward"))))
stopifnot(identical(partitioning(VegsoupPartition(fid, k = 2, method = "ward")),
	partitioning(VegsoupPartition(x, k = 2, method = "ward"))))
#	and can be calculated again
fid <- quiet(fidelity(r, verbose = FALSE))
stopifnot(inherits(fid, "VegsoupPartitionFidelity"))
