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
	stopifnot(identical(SpatialPolygonsVegsoup(x)$plot, p))
	stopifnot(sp::identicalCRS(SpatialPointsVegsoup(x), SpatialPolygonsVegsoup(x)))
	#	centers of polygons are the points
	stopifnot(all.equal(unname(sp::coordinates(SpatialPolygonsVegsoup(x))),
		unname(coordinates(x))))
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

#	arguments sp.points and sp.polygons
expo <- data.frame(plot = c("p1", "p2"), variable = "expo", value = c("N", "S"))
pt <- sp::SpatialPointsDataFrame(cbind(x = c(10, 11), y = c(50, 51)),
	data.frame(plot = c("p1", "p2")), proj4string = sp::CRS("EPSG:4326"))
x <- soup(expo, sp.points = pt)
inline(x)
stopifnot(all.equal(unname(coordinates(x)), cbind(c(11, 10), c(51, 50))))
y <- soup(expo, sp.points = pt, sp.polygons = SpatialPolygonsVegsoup(x))
inline(y)
stopifnot(all.equal(SpatialPolygonsVegsoup(x), SpatialPolygonsVegsoup(y)))
#	points from sites, polygons from argument
y <- soup(rbind(expo, lnglat), sp.polygons = SpatialPolygonsVegsoup(soup(lnglat)))
inline(y)
#	coordinate reference system of points is retained
pt2 <- sp::SpatialPointsDataFrame(cbind(c(400000, 400100), c(5200000, 5200100)),
	data.frame(plot = c("p1", "p2")), proj4string = sp::CRS("EPSG:32633"))
x <- soup(expo, sp.points = pt2)
inline(x)
stopifnot(sp::identicalCRS(pt2, SpatialPointsVegsoup(x)))
stopifnot(all.equal(sp::bbox(SpatialPolygonsVegsoup(x)[1, ])[, 1],
	c(x = 400095, y = 5200095)))
stopifnot(fails(soup(expo, sp.points = pt[1, ]), "no entry for plot p2"))
stopifnot(fails(soup(expo, sp.points = 1), "SpatialPointsDataFrame"))
stopifnot(fails(soup(expo, sp.points = pt, sp.polygons = SpatialPolygonsVegsoup(x)), "CRS"))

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
