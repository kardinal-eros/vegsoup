".elevation" <- function (obj) {
	.needs("geonames")
	#	cat("request heights for", nrow(obj), "coordinates")
	res <- suppressWarnings(unlist(apply(coordinates(obj), 1,
		function (x) geonames::GNsrtm3(lat = x[2], lng = x[1])[1])))
	if (any(res == -32768)) {
		res[res == -32768] <- 0
	}
	
	if (any(names(obj) == "elevation")) {
		obj$elevation.srtm <- res
	} else {
		obj$elevation <- res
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
