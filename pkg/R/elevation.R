#	elevation of plots from web services

#	read lines from URL, returns NULL if there is no such file or no connection
".readLinesURL" <- function (x, headers = NULL) {
	con <- url(x, headers = headers)
	on.exit(close(con))
	tryCatch(suppressWarnings(readLines(con, warn = FALSE, encoding = "UTF-8")),
		error = function (e) NULL)
}

#	Austrian Elevation Service by Manfred Egger, https://github.com/maegger
#	digital elevation model with a cell size of 10 m in EPSG:3857
#	There is a repository for each strip of 20 km from west to east and a text
#	file for each row of cells, which gives the lower left corner of a cell.
#	Lines are easting and elevation separated by a blank.
#	pt: geometry of class sfc
".elevationAustria" <- function (pt, read = .readLinesURL) {
	r <- rep(NA_real_, length(pt))
	
	ll <- st_coordinates(st_transform(pt, 4326))
	xy <- st_coordinates(st_transform(pt, 3857))
	cell <- floor(xy[, 1:2, drop = FALSE] / 10) * 10
	strip <- floor(xy[, 1] / 20000) * 20000
	file <- sprintf("https://raw.githubusercontent.com/maegger/%.0f/master/%.0f.txt",
		strip, cell[, 2])
	
	#	don't ask for plots that are clearly not in Austria
	i <- which(ll[, 1] > 9.4 & ll[, 1] < 17.3 & ll[, 2] > 46.3 & ll[, 2] < 49.1)
	
	#	plots can share a file
	for (f in unique(file[i])) {
		x <- read(f)
		if (is.null(x)) next
		x <- strsplit(.trim(x), "[[:space:]]+")
		x <- x[lengths(x) == 2]
		east <- as.numeric(vapply(x, "[", "", 1))
		h <- as.numeric(vapply(x, "[", "", 2))
		j <- i[file[i] == f]
		r[j] <- h[match(cell[j, 1], east)]
	}
	return(r)
}

#	Open Topo Data, https://www.opentopodata.org
#	limited to 100 locations for each request and one request per second
".elevationOpentopodata" <- function (pt, dataset, read = .readLinesURL, wait = 1.1) {
	.needs("jsonlite")
	r <- rep(NA_real_, length(pt))
	
	ll <- st_coordinates(st_transform(pt, 4326))
	i <- split(seq_along(pt), ceiling(seq_along(pt) / 100))
	for (j in seq_along(i)) {
		if (j > 1) Sys.sleep(wait)
		ii <- i[[j]]
		x <- read(paste0("https://api.opentopodata.org/v1/", dataset, "?locations=",
			paste(sprintf("%.6f,%.6f", ll[ii, 2], ll[ii, 1]), collapse = "%7C")))
		if (is.null(x)) next
		x <- jsonlite::fromJSON(paste(x, collapse = "\n"), simplifyVector = FALSE)$results
		#	results are in order of locations, elevation is NULL if there is no data
		if (length(x) != length(ii)) next
		r[ii] <- vapply(x, function (x) {
			if (is.null(x$elevation)) NA_real_ else as.numeric(x$elevation)
		}, numeric(1))
	}
	return(r)
}

#	elevation from both sources, NA if not available
#	pt: geometry of class sfc
".elevationPoints" <- function (pt, source = "auto", dataset = "eudem25m,mapzen") {
	r <- rep(NA_real_, length(pt))
	
	if (source != "opentopodata") {
		r <- .elevationAustria(pt)
		n <- sum(!is.na(r))
		if (n > 0) {
			message("elevation of ", n, " plot(s) from Austrian Elevation Service",
				" (CC BY 3.0 AT, geoland.at, (c) 2017 Manfred Egger)")
		}
	}
	if (source != "austria" & any(is.na(r) & !st_is_empty(pt))) {
		#	plots without coordinates can't be located
		i <- which(is.na(r) & !st_is_empty(pt))
		r[i] <- .elevationOpentopodata(pt[i], dataset)
		n <- sum(!is.na(r[i]))
		if (n > 0) {
			message("elevation of ", n, " plot(s) from Open Topo Data, ", dataset)
		}
	}
	return(r)
}

".elevation" <- function (obj, source = c("auto", "austria", "opentopodata"),
	dataset = "eudem25m,mapzen", ...) {
	source <- match.arg(source)
	r <- .elevationPoints(.geometry(obj), source, dataset)
	
	if (any(is.na(r))) {
		warning("no elevation available for plot(s) ",
			paste(rownames(obj)[is.na(r)], collapse = ", "), call. = FALSE)
	}
	
	r <- round(r, 1)
	if (any(names(obj) == "elevation")) {
		obj$elevation.dem <- r
	} else {
		obj$elevation <- r
	}
	return(obj)
}

setGeneric("elevation",
	function (obj, ...)
	standardGeneric("elevation")
)

setMethod("elevation",
	signature(obj = "Vegsoup"),
	.elevation
)
