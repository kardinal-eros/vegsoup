### spatial methods

#	bbox method
#	warning: returns bbox only for SpatialPoints!

setMethod("bbox",
	signature(obj = "Vegsoup"),
	function (obj) bbox(obj@sp.points)
)

#	coordinates method for class Vegsoup*
setMethod("coordinates",
	signature(obj = "Vegsoup"),
	function (obj) coordinates(obj@sp.points)
)

#	taken from SpatialPointsDataFrame-methods in package sp
setReplaceMethod("coordinates",
	signature(object = "Vegsoup", value = "ANY"),
	function (object, value) {
		#	only formula method
		if (!inherits(value, "formula")) {
			stop("only formula method is implemented (e.g. coordinates(x) <- ~X+Y", call. = FALSE)
		}	
		xy <- model.frame(value, sites(object))
		if (dim(xy)[2] == 2) {
			jj <- as.character(as.list(value)[[2]])[2:3]
			j <- match(jj, names(object))
		} else if (dim(xy)[2] == 3) { 
			jj <- c(as.character(as.list((as.list(value)[[2]])[2])[[1]])[2:3],
				as.character(as.list(value)[[2]])[3])
			j <- match(jj, names(object))
		}
		object@sp.points <- SpatialPointsDataFrame(
			coords = xy, data = slot(slot(object, "sp.points"), "data"),
			match.ID = FALSE)
		sites(object) <- sites(object)[, -j, drop = FALSE]
		return(object)
	}
)
		
#	proj4string method
setMethod("proj4string",
	signature(obj = "Vegsoup"),
	function (obj) proj4string(obj@sp.points)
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

#	hidden function to find coordinates, otherwise generate random points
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
				"\nuse random pattern for all plots", call. = FALSE)
		}
		random <- any(test)
	} else {
		if (!is.null(x) | !is.null(y)) {
			warning("need both variables longitude and latitude, ",
				"use random pattern for all plots", call. = FALSE)
		}
		random <- TRUE
	}

	if (random) r <- cbind(x = runif(n), y = runif(n))
	dimnames(r)[[1]] <- p
	return(r)
}	

#	coordinates method for class Sites
setMethod("coordinates",
	signature(obj = "Sites"),
	.coordinatesSites
)

#	hidden function to test if coordinates are decimal degrees
#	sp::is.projected is not reliable for EPSG codes if package sf is not installed
".longlat" <- function (obj) {
	crs <- comment(obj@proj4string)
	if (is.null(crs)) crs <- obj@proj4string@projargs
	r <- if (is.na(crs)) NA else try(terra::is.lonlat(crs), silent = TRUE)
	if (!is.logical(r) || is.na(r)) {
		#	unknown reference system, judge from the range of values
		xy <- coordinates(obj)
		r <- all(abs(xy[, 1]) <= 180) && all(abs(xy[, 2]) <= 90)
	}
	return(r)
}

#	hidden function to construct polygons around plot centers
".polygonsSites" <- function (obj, x, longlat = TRUE) {
	#	obj: Sites object
	#	x: matrix, as returned by coordinates(Y)
	#	longlat: are coordinates decimal degrees, otherwise meters are assumed
	
	#	corner lengths of polygons
	a <- variable(obj, "plsx") # variable returns NULL is column is missing
	b <- variable(obj, "plsy")
		
	#	test if we got the variables and if they can be converted to numeric
	#	otherwise, apply default of 10 m
	ab <- rep(10, nrow(x))
	if ( is.null(a) | is.null(b) )       a <- b <- ab
	if ( any(is.na(a)) | any(is.na(b)) ) a <- b <- ab
	if ( any(a == "") | any(b == "") )   a <- b <- ab
	#if (length(a) == 0 | length(a) == 0) a <- b <- ab
	
	#	nasty decimals
	a <- gsub(",", ".", a)
	b <- gsub(",", ".", b)
	
	#	now we ensure numeric
	a <- as.numeric(a)
	b <- as.numeric(b)
	
	#	corner length in decimal degrees
	#	1 degree of latitude in meters is
	#	assuming short distances this should be sufficiently accurate
	#	1 degree of longitude decreases with the cosine of latitude
	if (longlat) {
		m <- (2 * pi * (6371) / 360) * 1000
		a <- a / (m * cos(x[, 2] * pi / 180))
		b <- b / m
	}

	#	corners are half of the side length away from the plot center
	a <- a / 2
	b <- b / 2
		
	n <- nrow(x)
	ids <- rownames(x)
		
	r <- sapply(seq_len(n), function (i) {
		#	corners of the polygon
		xi <- x[rep(i, 5), ]
		ai <- a[i]
		bi <- b[i]
		#	signs for a and b, clock wise
		sa <- c(-1,+1,+1,-1,-1)
		sb <- c(+1,+1,-1,-1,+1)
		#	
		xi[] <- xi + c((ai * sa), (bi * sb))
		
		sp::Polygons(list(sp::Polygon(xi)), ids[i])
	} )
	
	d <- data.frame(plot = ids, row.names = ids, stringsAsFactors = FALSE)
	r <- sp::SpatialPolygonsDataFrame(sp::SpatialPolygons(r), data = d)
	return(r)
}


#setReplaceMethod("proj4string",
#	signature(obj = "Vegsoup", value = "character"),
#	function (obj, value) {
#		value <- CRS(value)
#		proj4string(obj@sp.points) <- value
#		obj
#	}
#)

setReplaceMethod("proj4string",
	signature(obj = "Vegsoup", value = "CRS"),
	function (obj, value) {
		proj4string(obj@sp.points) <- value
		proj4string(obj@sp.polygons) <- value
		obj
	}
)

setMethod("spTransform",
	signature(x = "Vegsoup", "CRS"),
	function (x, CRSobj, ...) {
		.needs("sf") # used by package sp
		x@sp.points <- spTransform(x@sp.points, CRSobj, ...)
		x@sp.polygons <- spTransform(x@sp.polygons, CRSobj, ...)
		return(x)
	}
)

#	get spatial points
setGeneric("SpatialPointsVegsoup",
	function (obj)
		standardGeneric("SpatialPointsVegsoup")
)
setMethod("SpatialPointsVegsoup",
	signature(obj = "Vegsoup"),
	function (obj) {
		obj@sp.points
	}
)
#if (!isGeneric("SpatialPoints<-")) {
#setGeneric("SpatialPointsVegsoup<-",
#	function (obj, value)
#		standardGeneric("SpatialPointsVegsoup<-")
#)
#}
#setReplaceMethod("SpatialPointsVegsoup",
#	signature(obj = "Vegsoup", value = "SpatialPointsDataFrame"),
#	function (obj, value) {
#		#	to do: needs checking of plot names
#		obj@sp.points <- value
#		return(obj)
#	}
#)

#	get spatial polygons
#if (!isGeneric("SpatialPolygons")) {
setGeneric("SpatialPolygonsVegsoup",
	function (obj)
		standardGeneric("SpatialPolygonsVegsoup")
)
#}
setMethod("SpatialPolygonsVegsoup",
	signature(obj = "Vegsoup"),
	function (obj) obj@sp.polygons
)

#if (!isGeneric("SpatialPolygons"))
#setGeneric("SpatialPolygonsVegsoup<-",
#	function (obj, value)
#		standardGeneric("SpatialPolygonsVegsoup<-")
#)

#setReplaceMethod("SpatialPolygonsVegsoup",
#	signature(obj = "Vegsoup", value = "SpatialPolygonsDataFrame"),
#	function (obj, value) {
#		#	to do: needs checking of plot names
#		obj@sp.polygons <- value
#		return(obj)
#	}
#)

#	dispatch on Spatial*
setAs(from = "Vegsoup", to = "SpatialPoints",
	def = function (from) {
		as(from@sp.points, "SpatialPoints")
	}
)

#	?dispatch on Spat*
setAs(from = "Vegsoup", to = "SpatVector",
	def = function (from) {
		vect(from@sp.points)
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
		from@sp.points
	}
)

#	plot spatial points
points.Vegsoup <- function (x, y = NULL, ...) {
	points(coordinates(x), ...)
}
setMethod("vect",
	signature(x = "Vegsoup"),
	function(x, ...) {
	terra::vect(x@sp.points)
	}
)

setMethod("project",
	signature(x = "Vegsoup"),
	function(x, y, partial = FALSE, ...) {

	# points
	pt <- vegsoup::vect(x@sp.points)
	pt <- terra::project(pt, y, ...)
	x@sp.points <- methods::as(pt, "SpatialPointsDataFrame")

	# polygons
	pg <- vegsoup::vect(x@sp.polygons)
	pg <- terra::project(pg, y, ...)
	x@sp.polygons <- methods::as(pg, "SpatialPolygonsDataFrame")

	return(x)
	}
)

#	allow y = terra CRS object too
#setMethod("project",
#  signature(x = "Vegsoup", y = "crs"),
#  function(x, y, ...) {
#	project(x, as.character(y), ...)
#  }
#)
