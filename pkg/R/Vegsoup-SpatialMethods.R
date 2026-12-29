### spatial methods

#	slot sites is of class sf, the geometry are the locations of plots

#	hidden function to get a coordinate reference system as defined in package sf
#	x: character, EPSG code or object of class crs (sf) or CRS (sp)
".crs" <- function (x) {
	if (inherits(x, "CRS")) {
		#	class CRS keeps the WKT string in a comment, old objects do not have one
		x <- if (is.null(comment(x))) x@projargs else comment(x)
	}
	if (is.character(x) && !is.na(x)) {
		#	deprecated syntax, there might be additional elements in old objects
		pattern <- "^.*\\+init=epsg:([0-9]+).*$"
		if (grepl(pattern, x, ignore.case = TRUE)) {
			x <- sub(pattern, "EPSG:\\1", x, ignore.case = TRUE)
		}
	}
	r <- st_crs(x)
	#	prefer the definition of the EPSG code to compare objects
	if (!is.na(r) && !is.na(r$epsg)) r <- st_crs(r$epsg)
	return(r)
}

#	hidden function to test if coordinate reference systems are the same
".sameCRS" <- function (x, y) {
	if (is.na(x) || is.na(y)) return(is.na(x) && is.na(y))
	x == y || identical(x$proj4string, y$proj4string)
}

#	hidden function to set the coordinate reference system without transformation
".setCRS" <- function (x, value) {
	st_set_crs(st_set_crs(x, NA), .crs(value))
}

#	hidden function to create points from a matrix of coordinates
".pointsGeometry" <- function (x, crs) {
	x <- as.matrix(x)
	dimnames(x) <- NULL
	st_sfc(lapply(seq_len(nrow(x)), function (i) st_point(x[i, ])), crs = .crs(crs))
}

#	hidden function to join sites data and geometry
".joinSites" <- function (x, geometry) {
	#	x: data.frame with plots as row names
	#	geometry: simple feature geometry list-column in order of x
	stopifnot(nrow(x) == length(geometry))
	#	do not overwrite variables
	j <- make.unique(c(names(x), "geometry"))[ncol(x) + 1]
	p <- rownames(x)
	x[[j]] <- geometry
	x <- st_sf(x, sf_column_name = j)
	rownames(x) <- p
	return(x)
}

#	hidden function to get the geometry of an object
".geometry" <- function (obj) {
	if (!inherits(obj@sites, "sf")) {
		stop("object was created with vegsoup before version 0.3-0, ",
			"use updateVegsoup() to convert it", call. = FALSE)
	}
	st_geometry(obj@sites)
}

#	hidden function to check geometry supplied by the user
#	empty: allow empty points, they represent missing coordinates
".checkPoints" <- function (x, empty = FALSE) {
	if (!all(st_is(x, "POINT")) || (!empty && any(st_is_empty(x)))) {
		stop("need geometry type POINT for all plots", call. = FALSE)
	}
	invisible(TRUE)
}

#	hidden function to find plots with coordinates, returns a logical vector
#	raises an error if there are none
".located" <- function (obj) {
	r <- !st_is_empty(.geometry(obj))
	if (!any(r)) {
		stop("object has no coordinates", call. = FALSE)
	}
	if (any(!r)) {
		warning("omit plot(s) without coordinates: ",
			paste(rownames(obj)[!r], collapse = ", "), call. = FALSE)
	}
	return(r)
}

#	hidden function to check argument sp.points, returns geometry in order of plots
".pointsPlots" <- function (obj, plots, crs) {
	if (inherits(obj, "SpatialPointsDataFrame")) {
		obj <- .joinSites(obj@data, .pointsGeometry(obj@coords, obj@proj4string))
	}
	if (!inherits(obj, "sf")) {
		stop("need an object of class sf or SpatialPointsDataFrame", call. = FALSE)
	}
	if (is.null(obj$plot)) {
		stop("sp.points must have a column plot", call. = FALSE)
	}
	p <- as.character(obj$plot)
	if (anyDuplicated(p)) {
		stop("duplicated plots in sp.points", call. = FALSE)
	}
	test <- setdiff(plots, p)
	if (length(test) > 0) {
		stop("sp.points has no entry for plot",
			ifelse(length(test) > 1, "s: ", " "),
			paste(test, collapse = ", "), call. = FALSE)
	}
	r <- st_geometry(obj)[ match(plots, p) ]
	.checkPoints(r)
	#	do not transform, but assign if missing
	.setCRS(r, if (is.na(st_crs(r))) crs else st_crs(r))
}

#	get sites data with geometry
setGeneric("as.sf",
	function (x, ...)
		standardGeneric("as.sf")
)

setMethod("as.sf",
	signature(x = "Vegsoup"),
	function (x, ...) {
		geometry <- .geometry(x)
		r <- sites(x)
		#	row names get lost in many file formats
		r <- cbind(plot = rownames(r), r[, names(r) != "plot", drop = FALSE],
			stringsAsFactors = FALSE)
		.joinSites(r, geometry)
	}
)

setAs(from = "Vegsoup", to = "sf",
	def = function (from) as.sf(from)
)

#	convert objects created before version 0.3-0,
#	and partitions created before version 0.3-24 (slot labels)
updateVegsoup <- function (x) {
	if (!inherits(x, "Vegsoup")) {
		stop("need an object of class Vegsoup*", call. = FALSE)
	}
	x <- .addLabels(x)
	if (inherits(x@sites, "sf")) return(x)

	#	slots that are not part of the class definition any more
	pt <- attr(x, "sp.points")
	if (is.null(pt)) stop("object has no slot sp.points", call. = FALSE)
	#	order of points and sites might not be the same
	i <- match(rownames(x@sites), as.character(pt@data$plot))
	if (any(is.na(i))) {
		stop("plots of slots sites and sp.points do not match", call. = FALSE)
	}
	r <- .joinSites(x@sites,
		.pointsGeometry(pt@coords[i, , drop = FALSE], pt@proj4string))
	attr(x, "sp.points") <- NULL
	attr(x, "sp.polygons") <- NULL
	x@sites <- r
	validObject(x)
	return(x)
}

#	bbox method
setMethod("bbox",
	signature(obj = "Vegsoup"),
	function (obj) {
		xy <- coordinates(obj)
		#	plots without coordinates have no extent
		r <- t(apply(xy, 2, function (x) {
			x <- x[!is.na(x)]
			if (length(x) > 0) range(x) else c(NA_real_, NA_real_)
		}))
		dimnames(r) <- list(colnames(xy), c("min", "max"))
		return(r)
	}
)

#	coordinates method for class Vegsoup*
setMethod("coordinates",
	signature(obj = "Vegsoup"),
	function (obj) {
		r <- st_coordinates(.geometry(obj))
		dimnames(r) <- list(rownames(obj@sites), c("x", "y", "z")[seq_len(ncol(r))])
		return(r)
	}
)

setReplaceMethod("coordinates",
	signature(object = "Vegsoup", value = "ANY"),
	function (object, value) {
		#	only formula method
		if (!inherits(value, "formula")) {
			stop("only formula method is implemented (e.g. coordinates(x) <- ~X+Y)", call. = FALSE)
		}
		x <- sites(object)
		j <- all.vars(value)
		if (!length(j) %in% 2:3 || !all(j %in% names(x))) {
			stop("formula must give two or three variables of sites(object)", call. = FALSE)
		}
		xy <- as.matrix(x[, j])
		if (!is.numeric(xy) || any(is.na(xy))) {
			stop("coordinates must be numeric without missing values", call. = FALSE)
		}
		#	the coordinate reference system is unknown
		object@sites <- .joinSites(x[, !names(x) %in% j, drop = FALSE],
			.pointsGeometry(xy, NA_character_))
		return(object)
	}
)
		
#	proj4string method
setMethod("proj4string",
	signature(obj = "Vegsoup"),
	function (obj) st_crs(.geometry(obj))$proj4string
)

#	hidden function to turn character coordinates into signed decimal degrees
#	negative: letter of the hemisphere with negative sign, "W" or "S"
".decimalDegrees" <- function (x, negative) {
	x <- as.character(x)
	r <- suppressWarnings(as.numeric(x))

	#	values that are not plain numbers, e.g. "13,45", "13.45 E" or "W 13.45"
	i <- which(is.na(r) & !is.na(x))
	xi <- gsub("\u2212", "-", x[i], fixed = TRUE) # typographic minus
	#	only the first letter is decisive, there is an "s" in "East", too
	hemisphere <- toupper(sub("^[^[:alpha:]]*([[:alpha:]]?).*$", "\\1", xi))
	xi <- gsub("[[:alpha:][:blank:]]", "", xi)
	minus <- grepl("^-", xi)
	#	any other punctuation is a decimal sign
	xi <- gsub("[[:punct:]]", ".", sub("^[+-]", "", xi))
	xi <- suppressWarnings(as.numeric(xi))
	r[i] <- ifelse(minus | hemisphere == negative, -xi, xi)

	return(r)
}

#	hidden function to find coordinates, missing coordinates are NA
".coordinatesSites" <- function (obj) {
	#	objects of class Sites are ordered by plot and variable
	p <- unique(obj$plot)
	n <- length(p)
	#	we may get NAs, but, if at least one instance of the variable
	#	was found, we get a vector of length p, otherwise variable() returns NULL
	x <- variable(obj, "longitude")
	y <- variable(obj, "latitude")

	if (!is.null(x) & !is.null(y)) {
		r <- cbind(x = .decimalDegrees(x, "W"), y = .decimalDegrees(y, "S"))
		test <- !is.finite(r[, 1]) | !is.finite(r[, 2])
		if (any(test)) {
			warning("missing or invalid coordinates for plot",
				ifelse(sum(test) > 1, "s: ", " "),
				paste(p[test], collapse = ", "),
				call. = FALSE)
			r[test, ] <- NA
		}
	} else {
		if (!is.null(x) | !is.null(y)) {
			warning("need both variables longitude and latitude, ",
				"coordinates are missing for all plots", call. = FALSE)
		}
		r <- matrix(NA_real_, nrow = n, ncol = 2, dimnames = list(NULL, c("x", "y")))
	}

	rownames(r) <- p
	return(r)
}	

#	coordinates method for class Sites
setMethod("coordinates",
	signature(obj = "Sites"),
	.coordinatesSites
)

#	class CRS (sp) or anything else accepted by sf::st_crs
setReplaceMethod("proj4string",
	signature(obj = "Vegsoup", value = "ANY"),
	function (obj, value) {
		obj@sites <- .joinSites(sites(obj), .setCRS(.geometry(obj), value))
		return(obj)
	}
)

setMethod("spTransform",
	signature(x = "Vegsoup", CRSobj = "ANY"),
	function (x, CRSobj, ...) {
		pt <- st_transform(.geometry(x), .crs(CRSobj), ...)
		x@sites <- .joinSites(sites(x), pt)
		return(x)
	}
)

#	get spatial points as defined in package sp
setGeneric("SpatialPointsVegsoup",
	function (obj)
		standardGeneric("SpatialPointsVegsoup")
)
setMethod("SpatialPointsVegsoup",
	signature(obj = "Vegsoup"),
	function (obj) {
		if (any(st_is_empty(.geometry(obj)))) {
			stop("class SpatialPointsDataFrame does not allow missing coordinates, ",
				"use as.sf()", call. = FALSE)
		}
		xy <- coordinates(obj)
		d <- data.frame(plot = rownames(xy), row.names = rownames(xy),
			stringsAsFactors = FALSE)
		sp::SpatialPointsDataFrame(xy, d,
			proj4string = as(st_crs(.geometry(obj)), "CRS"))
	}
)

#	defunct
SpatialPolygonsVegsoup <- function (obj) {
	.Defunct(msg = "SpatialPolygonsVegsoup is defunct, objects do not store polygons any more")
}

#	dispatch on Spatial*
setAs(from = "Vegsoup", to = "SpatialPoints",
	def = function (from) {
		as(SpatialPointsVegsoup(from), "SpatialPoints")
	}
)

#	?dispatch on Spat*
setAs(from = "Vegsoup", to = "SpatVector",
	def = function (from) {
		vect(from)
	}
)	

#	?dispatch on Spat*
setAs(from = "SpatVector", to = "SpatialPointsDataFrame",
	def  = function (from) {
		if (!inherits(from, "SpatVector")) {
			stop("object is not a terra::SpatVector")
		}

		if (!terra::geomtype(from) %in% "points") {
			stop("only point SpatVector objects can be converted to SpatialPointsDataFrame")
		}
				
	xy <- terra::crds(from, df = TRUE)
	x <- as.data.frame(from)
	crs <- terra::crs(from, proj = TRUE)
	if (is.na(crs) || crs == "") { crs <- NA_character_	}
	sp::SpatialPointsDataFrame(coords = xy, data = x, proj4string = sp::CRS(crs))
	}
)


setAs(from = "SpatVector", to = "SpatialPolygonsDataFrame",
	def  = function (from) {
	if (!inherits(from, "SpatVector")) {
		stop("object is not a terra::SpatVector")
	}

	if (!terra::geomtype(from) %in% "polygons") {
		stop("only polygon SpatVector objects can be converted to SpatialPolygonsDataFrame")
	}

	if (terra::nrow(from) == 0L) {
	  stop("SpatVector contains no geometries")
	}

	close.ring <- function (xy) {
		if (nrow(xy) < 3L) {
			stop("invalid polygon (fewer than 3 vertices)")
		}
		if (!isTRUE(all.equal(xy[ 1L, ], xy[ nrow(xy), ]))) {
			xy <- rbind(xy, xy[ 1L, , drop = FALSE ])
		}
		xy
	}

	g <- terra::geom(from, df = TRUE)

	ii <- sort(unique(g$geom))
	r <- vector("list", length(ii))

	for (i in seq_along(ii)) {
		gii <- ii[ i ]
		gi <- g[ g$geom == gii, , drop = FALSE] 

		# simple: take only the first part as the polygon ring
		p0 <- min(gi$part, na.rm = TRUE)
		r0 <- gi[gi$part == p0, c("x", "y"), drop = FALSE]

		xy <- close.ring(as.matrix(r0))
		r[[ i ]] <- sp::Polygons(list(sp::Polygon(xy)), ID = as.character(gii))
	}

	crs <- terra::crs(from, proj = TRUE)
	if (is.na(crs) || crs == "") crs <- NA_character_

	r <- sp::SpatialPolygons(r, proj4string = sp::CRS(crs))

	x <- as.data.frame(from)
	i <- vapply(r@polygons, function(p) p@ID, character(1))

	if (ncol(x) == 0L) {
		x <- data.frame(row.names = i)
	} else {
		rownames(x) <- i
	}

	sp::SpatialPolygonsDataFrame(r, data = x, match.ID = TRUE)
	}
)

setAs(from = "Vegsoup", to = "SpatialPointsDataFrame",
	def = function (from) {
		SpatialPointsVegsoup(from)
	}
)

#	plot spatial points
points.Vegsoup <- function (x, y = NULL, ...) {
	points(coordinates(x), ...)
}
setMethod("vect",
	signature(x = "Vegsoup"),
	function(x, ...) {
	terra::vect(as.sf(x)[, "plot"])
	}
)

setMethod("project",
	signature(x = "Vegsoup"),
	function(x, y, partial = FALSE, ...) {

	if (inherits(y, c("SpatRaster", "SpatVector"))) y <- terra::crs(y)
	spTransform(x, y)
	}
)

#	allow y = terra CRS object too
#setMethod("project",
#  signature(x = "Vegsoup", y = "crs"),
#  function(x, y, ...) {
#	project(x, as.character(y), ...)
#  }
#)
