#	regression tests for coordinates, plot polygons and the sites<- method
require(vegsoup)

#	helper functions
st <- function (longitude, latitude, ...) {
	d <- data.frame(longitude, latitude, ..., expo = "N")
	p <- paste0("p", seq_len(nrow(d)))
	new("Sites", data = data.frame(plot = p,
		variable = rep(names(d), each = nrow(d)),
		value = unlist(lapply(d, as.character))))
}
xy <- function (...) unname(coordinates(st(...)))
warns <- function (x) {
	tryCatch({ x; FALSE }, warning = function (w) TRUE)
}

#	coordinates keep their sign
stopifnot(all.equal(xy(c("13.45", "13.5"), c("47.1", "47.2")),
	cbind(c(13.45, 13.5), c(47.1, 47.2))))
stopifnot(all.equal(xy(c("-13.45", "-0.5"), c("-47.1", "47.2")),
	cbind(c(-13.45, -0.5), c(-47.1, 47.2))))
#	decimal comma, letters and blanks
stopifnot(all.equal(
	xy(c("-13,45", "13.45 W", "W 13,45", "13.45E", "13.45 East", "13.45 Ost"),
		c("47,1", "47.1S", "S 47.1", "47.1 N", "N47.1", "47.1")),
	cbind(c(-13.45, -13.45, -13.45, 13.45, 13.45, 13.45),
		c(47.1, -47.1, -47.1, 47.1, 47.1, 47.1))))

#	random coordinates only with a warning if there was something to use
stopifnot(warns(coordinates(st(c("13.45", "abc"), c("47.1", "47.2")))))
stopifnot(warns(coordinates(st(c("13.45", NA), c("47.1", "47.2")))))
x <- st("13.45", "47.1")
x1 <- x[x$variable != "latitude", ]
stopifnot(warns(coordinates(x1)))
stopifnot(identical(dim(suppressWarnings(coordinates(x1))), c(1L, 2L)))
stopifnot(!warns(coordinates(x[x$variable == "expo", ])))

#	side length of polygons in meters
species <- data.frame(plot = c("p1", "p1", "p2"), abbr = c("s1", "s2", "s1"),
	layer = "hl", cov = c("1", "2a", "+"))
taxonomy <- data.frame(abbr = c("s1", "s2"), taxon = c("S one", "S two"))
sides <- function (obj, longlat = TRUE) {
	r <- sapply(SpatialPolygonsVegsoup(obj)@polygons, function (x) {
		xy <- x@Polygons[[1]]@coords
		m <- 2 * pi * 6371000 / 360
		d <- apply(xy, 2, function (x) diff(range(x)))
		if (longlat) d * c(m * cos(mean(range(xy[, 2])) * pi / 180), m) else d
	})
	unname(r)
}
x <- Vegsoup(species, st(c(13, -19), c(47, 69), plsx = c(10, 4), plsy = c(20, 5)),
	taxonomy, coverscale = "braun.blanquet")
stopifnot(all.equal(sides(x), cbind(c(10, 20), c(4, 5)), tolerance = 1e-4))
stopifnot(all.equal(unname(coordinates(x)), cbind(c(13, -19), c(47, 69))))
#	default of 10 meters
x <- Vegsoup(species, st(c(13, 19), c(47, 69)), taxonomy,
	coverscale = "braun.blanquet")
stopifnot(all.equal(sides(x), matrix(10, 2, 2), tolerance = 1e-4))
#	projected coordinates are in meters
x <- Vegsoup(species, st(c(400000, 400100), c(5200000, 5200100)), taxonomy,
	coverscale = "braun.blanquet", proj4string = "EPSG:32633")
stopifnot(all.equal(sides(x, longlat = FALSE), matrix(10, 2, 2)))

#	recognize decimal degrees, does not depend on package sf
longlat <- function (crs, x = 13, y = 47) {
	vegsoup:::.longlat(sp::SpatialPoints(cbind(x, y), sp::CRS(crs)))
}
stopifnot(longlat("EPSG:4326"), longlat("+init=epsg:4326"))
stopifnot(longlat("+proj=longlat +datum=WGS84"))
stopifnot(!longlat("EPSG:32633"), !longlat("+proj=utm +zone=33 +datum=WGS84"))
stopifnot(longlat(NA_character_), !longlat(NA_character_, 400000, 5200000))

#	sites<- respects the order of value and keeps all slots in line
data(barmstein)
check <- function (x, i) {
	y <- x
	sites(y) <- sites(x)[i, ]
	p <- rownames(x)[i]
	stopifnot(identical(rownames(y), p))
	stopifnot(identical(rownames(sites(y)), p))
	stopifnot(identical(SpatialPointsVegsoup(y)$plot, p))
	stopifnot(identical(SpatialPolygonsVegsoup(y)$plot, p))
	stopifnot(identical(as.matrix(y)[p, colnames(x)], as.matrix(x)[p, ]))
	stopifnot(identical(sites(y)[p, ], sites(x)[p, ]))
	y
}
for (i in list(1:6, 6:1, c(2, 3, 1, 4, 5, 6), c(4, 6, 1, 3, 5, 2))) {
	check(barmstein, i)
}
x <- VegsoupPartition(barmstein, k = 2, method = "flexible")
y <- check(x, c(2, 3, 1, 4, 5, 6))
stopifnot(identical(names(partitioning(y)), rownames(y)))

#	rows must match
stopifnot(inherits(try(sites(x) <- sites(x)[1:3, ], silent = TRUE), "try-error"))
