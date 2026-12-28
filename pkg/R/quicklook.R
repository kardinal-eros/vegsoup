setGeneric("quicklook",
	function (x, ...)
		standardGeneric("quicklook")
)

#	hidden function to create the map
#	group: partitions of plots or NULL
".quicklook" <- function (x, group = NULL, provider, radius = 6, ...) {
	.needs("leaflet")
	i <- .located(x)
	pt <- .geometry(x)[i]
	if (is.na(st_crs(pt))) {
		#	coordinates without reference system can only be used if they are degrees
		xy <- st_coordinates(pt)
		if (any(abs(xy[, 1]) > 180 | abs(xy[, 2]) > 90)) {
			stop("coordinate reference system is missing, use proj4string(x) <- ",
				call. = FALSE)
		}
		st_crs(pt) <- 4326
	}
	xy <- st_coordinates(st_transform(pt, 4326))

	label <- rownames(x)[i]
	color <- "#D7301F"
	if (!is.null(group)) {
		group <- group[i]
		label <- paste0(label, ", partition ", group)
		k <- sort(unique(group))
		pal <- hcl.colors(length(k), "Dark 3")
		color <- pal[match(group, k)]
	}

	m <- leaflet::leaflet()
	for (i in provider) {
		m <- leaflet::addProviderTiles(m, i, group = i)
	}
	m <- leaflet::addCircleMarkers(m, lng = xy[, 1], lat = xy[, 2],
		label = label, radius = radius, color = "white", weight = 1, opacity = 1,
		fillColor = color, fillOpacity = 0.9, ...)
	if (length(provider) > 1) {
		m <- leaflet::addLayersControl(m, baseGroups = provider)
	}
	if (!is.null(group)) {
		m <- leaflet::addLegend(m, position = "bottomright", colors = pal,
			labels = k, title = "partition", opacity = 0.9)
	}
	m <- leaflet::addScaleBar(m, position = "bottomleft",
		options = leaflet::scaleBarOptions(imperial = FALSE))

	#	opens a browser window only in interactive sessions
	print(m)
	return(invisible(m))
}

setMethod("quicklook",
	signature(x = "Vegsoup"),
	function (x, provider = c("OpenTopoMap", "Esri.WorldImagery"), ...) {
		.quicklook(x, provider = provider, ...)
	}
)

setMethod("quicklook",
	signature(x = "VegsoupPartition"),
	function (x, provider = c("OpenTopoMap", "Esri.WorldImagery"), ...) {
		.quicklook(x, group = partitioning(x), provider = provider, ...)
	}
)
