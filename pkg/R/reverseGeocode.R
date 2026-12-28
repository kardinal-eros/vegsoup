#	coordinates and names of localities of plots
#	OpenStreetMap data served by Nominatim, https://nominatim.org
#	https://operations.osmfoundation.org/policies/nominatim/ demands not more than
#	one request per second, a user agent that identifies the application and to
#	keep results

.nominatimCache <- new.env(parent = emptyenv())

".nominatimRead" <- function (x) {
	.readLinesURL(x, headers = c("User-Agent" = paste0("R package vegsoup/",
		utils::packageVersion("vegsoup"),
		" (https://github.com/kardinal-eros/vegsoup)")))
}

#	list with the components of the address for each point
#	NULL if there is no result
#	pt: geometry of class sfc
".nominatim" <- function (pt, zoom, language, server, read = .nominatimRead, wait = 1.1) {
	.needs("jsonlite")
	ll <- st_coordinates(st_transform(pt, 4326))
	query <- sprintf("%s/reverse?format=jsonv2&layer=address&zoom=%d&accept-language=%s&lat=%.6f&lon=%.6f",
		sub("/+$", "", server), as.integer(zoom),
		utils::URLencode(language, reserved = TRUE), ll[, 2], ll[, 1])

	#	plots without coordinates can't be located
	query[st_is_empty(pt)] <- NA

	#	plots can share coordinates
	ask <- setdiff(unique(query[!is.na(query)]), ls(.nominatimCache))
	failed <- 0
	for (i in seq_along(ask)) {
		Sys.sleep(wait)
		x <- read(ask[i])
		if (is.null(x)) {
			#	the server might be busy, try once again after a longer break
			Sys.sleep(5 * wait)
			x <- read(ask[i])
		}
		if (is.null(x)) {
			failed <- failed + 1
			#	don't insist if the server is not available
			if (failed == 3) break
			next
		}
		failed <- 0
		x <- jsonlite::fromJSON(paste(x, collapse = "\n"), simplifyVector = FALSE)
		assign(ask[i], list(x$address), envir = .nominatimCache)
	}
	return(lapply(query, function (x) {
		if (is.na(x)) NULL else get0(x, .nominatimCache, ifnotfound = list(NULL))[[1]]
	}))
}

#	from country to settlement and optionally road
".locality" <- function (x, route = FALSE) {
	if (is.null(x)) return(NA_character_)
	first <- function (...) unlist(x[c(...)], use.names = FALSE)[1]
	r <- c(first("country"), first("state", "region"), first("county", "state_district"),
		first("municipality", "city", "town", "village"),
		first("village", "city_district", "borough", "suburb"),
		first("hamlet", "isolated_dwelling", "croft", "neighbourhood"),
		if (route) first("road"))
	#	a city can be a state or county too
	r <- unique(r[!is.na(r)])
	if (length(r) == 0) return(NA_character_)
	return(paste(r, collapse = ", "))
}

#	elevation, latitude, longitude and precision
#	ll: matrix with longitude and latitude
".coordinateString" <- function (ll, elevation, precision) {
	masl <- ifelse(is.na(elevation), "", sprintf("%.0f masl, ", round(elevation / 10) * 10))
	pm <- ifelse(is.na(precision), "", sprintf(", \u00B1%s m", format(precision, trim = TRUE)))
	r <- paste0(masl,
		sprintf("%.6f%s", abs(ll[, 2]), ifelse(ll[, 2] < 0, "S", "N")), ", ",
		sprintf("%.6f%s", abs(ll[, 1]), ifelse(ll[, 1] < 0, "W", "E")), pm)
	r[is.na(ll[, 1]) | is.na(ll[, 2])] <- NA
	return(r)
}

#	pt: geometry of class sfc, data: data frame that might give the precision
".reverseGeocode" <- function (pt, data, route = FALSE, language = "en",
	server = "https://nominatim.openstreetmap.org", ...) {
	#	precision in meters
	p <- intersect(c("horizontal.precision", "accuracy", "precision"), names(data))
	if (length(p) == 0) {
		message("no variable horizontal.precision, accuracy or precision found")
		p <- rep(NA_real_, length(pt))
	} else {
		p <- suppressWarnings(as.numeric(as.character(data[[p[1]]])))
	}

	#	administrative units contain the point, whereas the nearest road has the
	#	address of its own location, e.g. on the other side of a border
	a <- .nominatim(pt, zoom = 14, language, server, ...)
	if (route) {
		b <- .nominatim(pt, zoom = 17, language, server, ...)
		a <- Map(function (a, b) {
			if (!is.null(a)) a$road <- b$road
			a
		}, a, b)
	}
	locality <- vapply(a, .locality, "", route = route, USE.NAMES = FALSE)
	if (any(!is.na(locality))) {
		message("locality of ", sum(!is.na(locality)),
			" plot(s) from Nominatim, data (c) OpenStreetMap contributors, ODbL 1.0")
	}
	if (any(is.na(locality))) {
		warning("no locality available for ", sum(is.na(locality)), " plot(s)",
			call. = FALSE)
	}

	return(cbind(
		coordinate.string = .coordinateString(st_coordinates(st_transform(pt, 4326)),
			.elevationPoints(pt), p),
		locality = locality))
}

#if(!isGeneric("reverseGeocode")) {
setGeneric("reverseGeocode",
	function (x, ...)
		standardGeneric("reverseGeocode")
)
#}

setMethod("reverseGeocode",
	signature(x = "Vegsoup"),
	function (x, ...) {
		r <- .reverseGeocode(.geometry(x), sites(x), ...)
		x$coordinate.string <- r[, "coordinate.string"]
		x$locality <- r[, "locality"]
		return(x)
	}
)

setMethod("reverseGeocode",
	signature(x = "SpatialPointsDataFrame"),
	function (x, ...) {
		y <- st_as_sf(x)
		if (is.na(st_crs(y))) y <- st_set_crs(y, 4326)
		return(.reverseGeocode(st_geometry(y), slot(x, "data"), ...))
	}
)
