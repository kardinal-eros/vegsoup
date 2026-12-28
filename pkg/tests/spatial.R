#	regression tests for coordinates, geometry and the sites<- method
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

#	missing coordinates, with a warning only if there was something to use
stopifnot(warns(coordinates(st(c("13.45", "abc"), c("47.1", "47.2")))))
stopifnot(warns(coordinates(st(c("13.45", NA), c("47.1", "47.2")))))
x <- st("13.45", "47.1")
x1 <- x[x$variable != "latitude", ]
stopifnot(warns(coordinates(x1)))
stopifnot(identical(dim(suppressWarnings(coordinates(x1))), c(1L, 2L)))
stopifnot(!warns(coordinates(x[x$variable == "expo", ])))

#	geometry of objects created by Vegsoup()
fails <- function (x, pattern) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(pattern, r)
}
species <- data.frame(plot = c("p1", "p1", "p2"), abbr = c("s1", "s2", "s1"),
	layer = "hl", cov = c("1", "2a", "+"))
taxonomy <- data.frame(abbr = c("s1", "s2"), taxon = c("S one", "S two"))
x <- Vegsoup(species, st(c(13, -19), c(47, 69)), taxonomy,
	coverscale = "braun.blanquet")
stopifnot(inherits(x@sites, "sf"), identical(class(sites(x)), "data.frame"))
stopifnot(identical(names(x), "expo"), identical(names(sites(x)), "expo"))
stopifnot(all.equal(coordinates(x), matrix(c(13, -19, 47, 69), 2,
	dimnames = list(c("p1", "p2"), c("x", "y")))))
stopifnot(all.equal(unname(bbox(x)), cbind(c(-19, 47), c(13, 69))))
stopifnot(sf::st_crs(x@sites) == sf::st_crs(4326))
#	idioms used in scripts, class CRS is available without package sp
stopifnot(!"package:sp" %in% search())
y <- x
y$longitude <- c(14, 15)
y$latitude <- c(48, 49)
coordinates(y) <- ~longitude+latitude
stopifnot(is.na(proj4string(y)))
proj4string(y) <- CRS("+init=epsg:4326")
rownames(y) <- c("q1", "q2")
stopifnot(all.equal(unname(coordinates(bind(x, y))), cbind(c(13, -19, 14, 15), c(47, 69, 48, 49))))
z <- data.frame(coordinates(y), sites(y))
coordinates(z) <- ~x+y
proj4string(z) <- CRS("+init=epsg:4326")
stopifnot(all.equal(unname(terra::crds(vect(z))), unname(coordinates(y))))
#	Swiss grid, the origin is in Bern
y$x <- 600000
y$y <- 200000
coordinates(y) <- ~x+y
proj4string(y) <- CRS("+init=epsg:21781")
y <- spTransform(y, CRS("+init=epsg:4326"))
stopifnot(all.equal(unname(coordinates(y)[1, ]), c(7.4386, 46.9511), tolerance = 1e-5))

#	projected coordinates
y <- Vegsoup(species, st(c(400000, 400100), c(5200000, 5200100)), taxonomy,
	coverscale = "braun.blanquet", proj4string = "EPSG:32633")
stopifnot(identical(colnames(coordinates(y)), c("x", "y")))
stopifnot(grepl("+proj=utm +zone=33", proj4string(y), fixed = TRUE))
#	bind transforms to the reference system of the first object
rownames(y) <- c("q1", "q2")
z <- bind(x, y)
stopifnot(sf::st_crs(z@sites) == sf::st_crs(x@sites))
stopifnot(all.equal(coordinates(z), rbind(coordinates(x), coordinates(spTransform(y, "EPSG:4326")))))
z <- bind(y, x)
stopifnot(sf::st_crs(z@sites) == sf::st_crs(y@sites))
stopifnot(all.equal(coordinates(z)[rownames(y), ], coordinates(y)))
y$X <- 1:2
y$Y <- 1:2
coordinates(y) <- ~X+Y
stopifnot(fails(bind(x, y), "missing for some objects"))

#	coordinate reference systems as class CRS, character and deprecated syntax
for (crs in list("EPSG:32633", 32633, sf::st_crs(32633), sp::CRS("EPSG:32633"),
	"+init=epsg:32633", "+init=epsg:32633 +proj=utm +zone=33 +datum=WGS84")) {
	z <- spTransform(x, crs)
	stopifnot(sf::st_crs(z@sites) == sf::st_crs(32633))
	stopifnot(all.equal(unname(coordinates(z)[1, 1]), 348000, tolerance = 1e-2))
}
stopifnot(all.equal(coordinates(project(z, "EPSG:4326")), coordinates(x)))

#	as.sf()
z <- as.sf(x)
stopifnot(inherits(z, "sf"), identical(z$plot, rownames(x)), identical(z$expo, x$expo))
stopifnot(identical(z, as(x, "sf")))
y <- x
sites(y) <- z
stopifnot(identical(sites(y), sites(x)), identical(coordinates(y), coordinates(x)))
#	assign and move
sites(y) <- sf::st_transform(z[2:1, ], 32633)
stopifnot(identical(rownames(y), c("p2", "p1")))
stopifnot(all.equal(coordinates(spTransform(y, "EPSG:4326")), coordinates(x)[2:1, ]))
stopifnot(fails(sites(y) <- sf::st_cast(z, "MULTIPOINT"), "POINT"))

#	a variable named geometry is not overwritten
y <- x
y$geometry <- 1:2
stopifnot(identical(names(y), c("expo", "geometry")), identical(y$geometry, 1:2))
stopifnot(identical(coordinates(y), coordinates(x)))
y$geometry <- NULL
stopifnot(identical(sites(y), sites(x)))

#	rename plots and variables
rownames(y) <- c("a", "b")
names(y) <- "exposition"
stopifnot(identical(rownames(coordinates(y)), c("a", "b")), identical(names(y), "exposition"))
z <- bind(y, x)
stopifnot(all.equal(coordinates(z)[c("p2", "a"), ], coordinates(x)[2:1, ],
	check.attributes = FALSE))

#	overlay, the second polygon covers the first plot
sq <- function (x, y, d = 1) {
	sf::st_polygon(list(cbind(x + d * c(-1, 1, 1, -1, -1), y + d * c(-1, -1, 1, 1, -1))))
}
pg <- sf::st_sf(id = c("A", "B"), geometry = sf::st_sfc(sq(0, 0), sq(13, 47), crs = 4326))
for (p in list(pg, terra::vect(pg), as(pg, "Spatial"))) {
	stopifnot(identical(as.character(over(x, p)$id), c("B", NA)))
}
stopifnot(fails(over(x, sf::st_transform(pg, 32633)), "CRS mismatch"))

#	terra
stopifnot(identical(as.data.frame(vect(x))$plot, rownames(x)))
stopifnot(all.equal(unname(terra::crds(vect(x))), unname(coordinates(x))))

#	objects created before version 0.3-0, points are not in order of sites
old <- readRDS("vegsoup-0.2-12.rds")
data(barmstein)
stopifnot(fails(sites(old), "updateVegsoup"), fails(coordinates(old), "updateVegsoup"))
x <- updateVegsoup(old)
stopifnot(validObject(x), inherits(x, "VegsoupPartition"))
stopifnot(all.equal(coordinates(x), coordinates(barmstein)[rownames(x), ]))
stopifnot(identical(sites(x), old@sites), identical(partitioning(x), old@part))
stopifnot(is.null(attr(x, "sp.points")), is.null(attr(x, "sp.polygons")))
stopifnot(identical(updateVegsoup(x), x))

#	polygons are defunct
stopifnot(fails(SpatialPolygonsVegsoup(x), "defunct"))

#	sites<- respects the order of value and keeps all slots in line
check <- function (x, i) {
	y <- x
	sites(y) <- sites(x)[i, ]
	p <- rownames(x)[i]
	stopifnot(identical(rownames(y), p))
	stopifnot(identical(rownames(sites(y)), p))
	stopifnot(identical(SpatialPointsVegsoup(y)$plot, p))
	stopifnot(identical(coordinates(y), coordinates(x)[p, ]))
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

#	stackCoordinates() keeps plot names and elevation of a data source
data(barmstein)
file <- tempfile(fileext = ".gpkg")
sf::st_write(as.sf(barmstein)[, c("plot", "elevation")], file, layer = "plots",
	quiet = TRUE)
xy <- stackCoordinates(file, layer = "plots", schema = "plot")
stopifnot(setequal(xy$plot, rownames(barmstein)))
stopifnot(all.equal(coordinates(xy)[rownames(barmstein), ],
	coordinates(barmstein), tolerance = 1e-6))
xy <- stackCoordinates(file, layer = "plots", schema = c("plot", "elevation"))
stopifnot(all(as.numeric(variable(xy, "elevation")[rownames(barmstein)]) ==
	barmstein$elevation))

#	elevation(), without internet connection
pt <- sf::st_sfc(sf::st_point(c(13.0044, 47.7125)), sf::st_point(c(13.00441, 47.7125)),
	sf::st_point(c(-3, 40)), sf::st_point(c(13.45, 48.58)), crs = 4326)
files <- character()
read <- function (x) {
	files <<- c(files, x)
	if (grepl("/1440000/master/6059150.txt", x, fixed = TRUE)) {
		c("1447630 1500", "1447640 1501.5", "1447650 1502")
	}
}
r <- vegsoup:::.elevationAustria(pt, read)
#	plots share a file, plots outside of Austria are not requested
stopifnot(length(files) == 2, all(grepl("^https://raw.githubusercontent.com/maegger/14", files)))
stopifnot(identical(r, c(1501.5, 1501.5, NA, NA)))
#	coordinates are transformed
stopifnot(identical(r, vegsoup:::.elevationAustria(sf::st_transform(pt, 31287), read)))

if (requireNamespace("jsonlite", quietly = TRUE)) {
	files <- character()
	read <- function (x) {
		files <<- c(files, x)
		if (length(files) == 2) return(NULL) # server is not available
		n <- length(strsplit(x, "%7C", fixed = TRUE)[[1]])
		c("{\"status\": \"OK\", \"results\": [",
			paste(c("{\"elevation\": null}", sprintf("{\"elevation\": %d.25}", 2:n)),
				collapse = ","), "]}")
	}
	r <- vegsoup:::.elevationOpentopodata(rep(pt[1], 205), "eudem25m", read, wait = 0)
	stopifnot(length(files) == 3)
	stopifnot(grepl("/v1/eudem25m?locations=47.712500,13.004400%7C", files[1], fixed = TRUE))
	stopifnot(identical(r, c(NA, 2:100 + 0.25, rep(NA, 100), NA, 2:5 + 0.25)))
}

#	reverseGeocode(), without internet connection
if (requireNamespace("jsonlite", quietly = TRUE)) {
	files <- character()
	read <- function (x) {
		files <<- c(files, x)
		if (grepl("lon=13.45", x, fixed = TRUE)) return("{\"error\":\"Unable to geocode\"}")
		if (grepl("lon=-3", x, fixed = TRUE)) return(NULL) # server is not available
		"{\"address\": {\"village\": \"A\", \"county\": \"B\", \"state\": \"C\", \"country\": \"D\", \"road\": \"E\"}}"
	}
	geocode <- function (pt) {
		vegsoup:::.nominatim(pt, 14, "de,en", "https://example.org/", read, wait = 0)
	}
	#	plots share coordinates
	pt2 <- pt[c(1, 1, 3, 4)]
	r <- geocode(pt2)
	#	a failed request is repeated once
	stopifnot(length(files) == 4, files[1] == paste0("https://example.org/reverse?format=jsonv2",
		"&layer=address&zoom=14&accept-language=de%2Cen&lat=47.712500&lon=13.004400"))
	stopifnot(identical(vapply(r, vegsoup:::.locality, ""), c("D, C, B, A", "D, C, B, A", NA, NA)))
	stopifnot(vegsoup:::.locality(r[[1]], route = TRUE) == "D, C, B, A, E")
	#	results are kept, only failed requests are sent again
	r <- geocode(sf::st_transform(pt2, 31287))
	stopifnot(length(files) == 6)
	#	names are not repeated
	stopifnot(vegsoup:::.locality(list(city = "Wien", state = "Wien", country = "A")) == "A, Wien")
}
stopifnot(identical(vegsoup:::.coordinateString(cbind(c(13.0044, -3), c(47.7125, -40)),
	c(1234, NA), c(5, NA)),
	c("1230 masl, 47.712500N, 13.004400E, \u00B15 m", "40.000000S, 3.000000W")))

#	quicklook(), the map is not opened in non-interactive sessions
if (requireNamespace("leaflet", quietly = TRUE)) {
	data(windsfeld)
	calls <- function (m, method) {
		Filter(function (i) i$method == method, m$x$calls)
	}
	m <- quicklook(windsfeld)
	stopifnot(inherits(m, "leaflet"), length(calls(m, "addProviderTiles")) == 2,
		length(calls(m, "addLayersControl")) == 1, length(calls(m, "addLegend")) == 0)
	a <- calls(m, "addCircleMarkers")[[1]]$args
	stopifnot(all.equal(cbind(a[[2]], a[[1]]), unname(coordinates(windsfeld))))
	#	projected coordinates are transformed
	y <- spTransform(windsfeld, CRS("EPSG:31287"))
	b <- calls(quicklook(y), "addCircleMarkers")[[1]]$args
	stopifnot(all.equal(b[1:2], a[1:2], tolerance = 1e-7))
	#	without reference system only degrees can be used
	y@sites <- sf::st_set_crs(y@sites, NA)
	stopifnot(fails(quicklook(y), "reference system is missing"))
	y <- windsfeld
	y@sites <- sf::st_set_crs(y@sites, NA)
	b <- calls(quicklook(y), "addCircleMarkers")[[1]]$args
	stopifnot(all.equal(b[1:2], a[1:2]))
	#	one color for each partition, a single map does not need a control
	x <- VegsoupPartition(windsfeld, k = 3)
	m <- quicklook(x, provider = "BasemapAT.basemap", radius = 4)
	stopifnot(length(calls(m, "addLayersControl")) == 0)
	l <- calls(m, "addLegend")[[1]]$args[[1]]
	b <- calls(m, "addCircleMarkers")[[1]]$args
	stopifnot(length(unique(l$colors)) == 3, b[[3]] == 4,
		all(b[[6]]$fillColor == l$colors[partitioning(x)]))
	stopifnot(fails(quicklook(x, provider = "none"), "."))
}
