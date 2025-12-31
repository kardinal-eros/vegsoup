setMethod("over",
	signature(x = "Vegsoup", y = "SpatialPolygonsDataFrame"), 
		function(x, y, returnList = FALSE, fn = NULL, ...) {
			p <- SpatialPointsVegsoup(x)
			stopifnot("CRS mismatch between Vegsoup* object and SpatVector." = sp::identicalCRS(p, y))
			sites(x) <- cbind(sites(x), sp::over(p, y))
			return(x)
		}
)

setMethod("over",
	signature(x = "Vegsoup", y = "SpatVector"),
		function(x, y, returnList = FALSE, fn = NULL, ...) {
		 	p <- SpatialPointsVegsoup(x)
		 	p <- terra::vect(p)	
		 	stopifnot("CRS mismatch between Vegsoup* object and SpatVector." = terra::same.crs(p, y))	
		 	i <- terra::extract(y, p)
				
		 	sites(x) <- cbind(sites(x), i[ ,-1, drop = FALSE ])
		 	return(x)
})
