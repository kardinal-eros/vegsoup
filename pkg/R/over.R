#	hidden function to add attributes of polygons to sites
".over" <- function (x, y) {
	y <- st_as_sf(y)
	pt <- .geometry(x)
	if (!.sameCRS(st_crs(pt), .crs(st_crs(y)))) {
		stop("CRS mismatch between Vegsoup* object and polygons.", call. = FALSE)
	}
	#	planar geometry, take the first polygon if there are more
	i <- st_intersects(st_set_crs(pt, NA), st_set_crs(st_geometry(y), NA))
	i <- vapply(i, function (x) x[1], integer(1))
	sites(x) <- cbind(sites(x), st_drop_geometry(y)[i, , drop = FALSE])
	return(x)
}

setMethod("over",
	signature(x = "Vegsoup", y = "SpatialPolygonsDataFrame"), 
	function (x, y, returnList = FALSE, fn = NULL, ...) .over(x, y)
)

setMethod("over",
	signature(x = "Vegsoup", y = "SpatVector"),
	function (x, y, returnList = FALSE, fn = NULL, ...) .over(x, y)
)

setMethod("over",
	signature(x = "Vegsoup", y = "sf"),
	function (x, y, returnList = FALSE, fn = NULL, ...) .over(x, y)
)
