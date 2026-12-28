#	errors that used to change data without notice
library(vegsoup)
data(windsfeld)

fails <- function (x, pattern) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(pattern, r)
}
warns <- function (x) {
	tryCatch({ x; FALSE }, warning = function (w) TRUE)
}

z <- data.frame(abbr = c("a", "b", "c"), taxon = c("A a", "B b", "C c"))
y <- data.frame(plot = c("p1", "p2", "p3"), altitude = c(1200, 2100, 1300))
soup <- function (cov, scale = "percentage", sites = y) {
	x <- data.frame(plot = c("p1", "p1", "p2", "p2", "p3"),
		abbr = c("a", "b", "a", "c", "b"), layer = c("hl", "sl", "hl", "hl", "hl"),
		cov = cov)
	Vegsoup(x, stackSites(sites), z, scale)
}

#	write.verbatim: values are printed as they are, columns are aligned
body <- function (x) {
	x <- x[(grep("BEGIN TABLE", x) + 1):(grep("END TABLE", x) - 1)]
	do.call("rbind", lapply(strsplit(x, " +"), tail, 3))
}
x <- soup(c("10", "20", "5", "100", "0.5"))
r <- suppressMessages(write.verbatim(x, select = "altitude"))
m <- as.matrix(x, typeof = "character", mode = "R")
m[m == "0"] <- "."
stopifnot(identical(body(r), unname(m)),
	all(c("10", "20", "5", "100", "0.5") %in% body(r)))
i <- grep("BEGIN|END", r)
stopifnot(length(unique(nchar(r[-i]))) == 1)
#	codes that contain a zero
x <- soup(c("01", "10", "r", "a", "02"), "doing")
r <- suppressMessages(write.verbatim(x, select = "altitude", abbreviate = FALSE))
stopifnot(all(c("01", "10", "02") %in% body(r)))
#	single characters as before, header and body have the same width
r <- suppressMessages(write.verbatim(windsfeld[1:5, ], select = "altitude"))
stopifnot(length(unique(nchar(r[-grep("BEGIN|END", r)]))) == 1)

#	layers: low cover is retained, integers remain integers
x <- soup(c(0.1, 0.4, 5, 0.03, 2.4))
r <- layers(x, "0l")
stopifnot(all((as.numeric(r) > 0) == (as.logical(r) > 0)),
	all.equal(as.vector(as.numeric(r)["p2", c("a@0l", "c@0l")]), c(5, 0.03)))
stopifnot(all((as.numeric(layers(x, "0l", dec = 1)) > 0) == (as.logical(r) > 0)))
r <- layers(soup(c(50, 20, 5, 1, 2.4)), "0l")
stopifnot(identical(sort(unique(as.vector(as.numeric(r)))), c(0, 1, 2, 5, 20, 50)))

#	bind: settings are retained if they are the same
x <- windsfeld
decostand(x) <- c("hellinger")
vegdist(x) <- "euclidean"
r <- bind(x[1:20, ], x[21:40, ])
stopifnot(!warns(bind(x[1:20, ], x[21:40, ])),
	vegdist(r) == "euclidean", decostand(r) == "hellinger")
stopifnot(warns(bind(x[1:20, ], windsfeld[21:40, ])))
r <- suppressWarnings(bind(x[1:20, ], windsfeld[21:40, ]))
stopifnot(vegdist(r) == "bray", is.null(decostand(r)))
decostand(x) <- c("pa", "total")
p <- VegsoupPartition(x, k = 3)
pp <- lapply(1:3, function (i) partition(p, i))
stopifnot(!warns(do.call("bind", pp)))
r <- do.call("bind", pp)
stopifnot(vegdist(r) == "euclidean", identical(decostand(r), c("pa", "total")),
	all(partitioning(r) == partitioning(p)[rownames(r)]))
#	most frequent settings
pp[[1]]@decostand <- new("decostand", method = NULL)
stopifnot(warns(do.call("bind", pp)),
	identical(decostand(suppressWarnings(do.call("bind", pp))), c("pa", "total")))

#	invalid cover values
stopifnot(
	fails(soup(c(-5, 1, 1, 1, 1)), "plot p1, a: -5"),
	fails(soup(c(1, 1, 1, 300, 1)), "plot p2, c: 300"),
	fails(soup(c("1", "x", "1", "1", "1")), "plot p1, b: x"),
	fails(soup(c(-5, 1, 1, 1, 1), "counts"), "counts"),
	max(as.matrix(soup(c(1, 1, 1, 300, 1), "counts"))) == 300)
x <- as.matrix(soup(c("0,5", "10", "12,25", "1", "100")))
stopifnot(all.equal(as.vector(x["p1", c("a@hl", "b@sl")]), c(0.5, 10)),
	x["p2", "a@hl"] == 12.25)

#	missing coordinates: none for all plots, or only for some of them
x <- soup(1:5)
stopifnot(!warns(soup(1:5)), all(is.na(coordinates(x))),
	identical(rownames(coordinates(x)), rownames(x)), all(is.na(bbox(x))))
invisible(capture.output(show(x)))
stopifnot(fails(ext(x), "no coordinates"), fails(KML(x, tempfile()), "no coordinates"),
	fails(SpatialPointsVegsoup(x), "missing coordinates"))
s <- cbind(y, longitude = c(13, NA, 14), latitude = c(47, 47.5, 48))
stopifnot(warns(soup(1:5, sites = s)))
x <- suppressWarnings(soup(1:5, sites = s))
stopifnot(identical(unname(is.na(coordinates(x)[, "x"])), c(FALSE, TRUE, FALSE)),
	all.equal(as.vector(bbox(x)), c(13, 47, 14, 48)))
invisible(capture.output(show(x)))
stopifnot(all(is.na(coordinates(x["p2", ]))), nrow(bind(x[1:2, ], x[3, ])) == 3)
r <- spTransform(x, "EPSG:31287")
stopifnot(identical(is.na(coordinates(r)), is.na(coordinates(x))))
#	sites with geometry can be written back
r <- x
sites(r) <- as.sf(x)
stopifnot(identical(coordinates(r), coordinates(x)))
#	spatial queries give NA
g <- terra::rast(xmin = 12, xmax = 15, ymin = 46, ymax = 49, resolution = 1,
	crs = "EPSG:4326", vals = 1:9)
stopifnot(identical(is.na(extract(g, x)), c(FALSE, TRUE, FALSE)))
f <- tempfile()
stopifnot(warns(KML(x, f)))
r <- suppressWarnings(KML(x, f))
stopifnot(sum(grepl("<Placemark>", r, fixed = TRUE)) == 2, !any(grepl("NA,", r, fixed = TRUE)))
p <- VegsoupPartition(x, clustering = c(1, 2, 3))
r <- suppressWarnings(KML(p, f))
stopifnot(sum(grepl("<Placemark>", r, fixed = TRUE)) == 2, any(grepl("partition 3", r)))
#	web services are not asked for plots without coordinates
ask <- function (x, ...) { stopifnot(!grepl("NA|NaN", x)); NULL }
pt <- sf::st_geometry(as.sf(x))
stopifnot(
	all(is.na(vegsoup:::.elevationAustria(pt, read = ask))),
	all(sapply(vegsoup:::.nominatim(pt, 14, "en", "http://localhost", read = ask, wait = 0),
		is.null)),
	identical(is.na(vegsoup:::.coordinateString(sf::st_coordinates(pt), c(1, 2, 3), NA)),
		c(FALSE, TRUE, FALSE)))
