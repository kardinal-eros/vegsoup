#	inherited visulalisation method
#if (!isGeneric("gvisMap")) {
setGeneric("quicklook",
	function (x)
		standardGeneric("quicklook")
)
#}

#	gvisMap package
setMethod("quicklook",
	signature(x = "Vegsoup"),
	function (x) {
		.needs("googleVis")
		xy <- coordinates(x)
		df <- data.frame(LatLong = paste(xy[, 2], xy[, 1], sep = ":"),
			Tip = rownames(xy))
		m <- googleVis::gvisMap(df, "LatLong" , "Tip")
		plot(m)
		return(invisible(m))
	}
)